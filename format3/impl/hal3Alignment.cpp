/*
 * HAL format 3: reading an alignment.  See hal3Alignment.h.
 */
#include "hal3Alignment.h"

#include <algorithm>
#include <cstdlib>
#include <cstring>
#include <stdexcept>
#include <thread>

using namespace std;

namespace hal3 {

namespace {
/* a member read whole into memory: the handle owns the bytes */
struct Held {
    char *data;
    int64_t n;
};

int64_t heldRead(void *ctx, void *buf, int64_t off, int64_t len) {
    const Held *h = (const Held *)ctx;
    if (off < 0 || off > h->n) return -1;
    const int64_t n = min(len, h->n - off);
    memcpy(buf, h->data + off, (size_t)n);
    return n;
}

void heldClose(void *ctx) {
    Held *h = (Held *)ctx;
    free(h->data);
    delete h;
}

const lmap_io_backend HELD = {"hal3-held", heldRead, heldClose};

/* io's bytes, in a new handle; io is closed */
lmap_io *readWhole(lmap_io *io, const string &path) {
    unique_ptr<lmap_io, void (*)(lmap_io *)> in(io, lmap_io_close);
    const int64_t n = lmap_io_size(io), STEP = (int64_t)16 << 20;
    if (n < 0) throw runtime_error("cannot read " + path);
    unique_ptr<Held, void (*)(void *)> h(new Held{(char *)malloc((size_t)max<int64_t>(n, 1)), n}, heldClose);
    if (!h->data) throw runtime_error("no memory to hold " + path + " (" + to_string(n) + " bytes)");
    for (int64_t off = 0; off < n; off += STEP)
        if (lmap_pread(io, h->data + off, off, min(STEP, n - off)) != 0) throw runtime_error("cannot read " + path);
    lmap_io *out = lmap_io_open_backend(&HELD, h.get(), n);
    if (!out) throw runtime_error("no memory to hold " + path);
    h.release();
    return out;
}
}

/* Nothing is thrown out of call_once: an exception leaving it relies on pthread_once
 * unwinding, which some runtimes (musl, ThreadSanitizer) do not support -- the other
 * threads would wait forever.  A failure is recorded and thrown after. */
void Genome::open() const {
    call_once(_opened, [this]() {
        string path = _alignment->path() + ":" + _entry->hgnPath;
        try {
            lmap_io *io = _alignment->store().openMember(_entry->hgnPath);
            if (io && _hold) {
                io = readWhole(io, path);
                _held = (uint64_t)lmap_io_size(io);
            }
            lmap_file *f = lmap_open_io(io, 1);
            if (!f) throw runtime_error("cannot open genome file " + path);
            const char *g = lmap_meta_get(f, "hal.genome");
            if (!g || _entry->name != g) {
                lmap_close(f);
                throw runtime_error(path + " is not the genome file of " + _entry->name);
            }
            uint32_t n = lmap_n_members(f, 0);
            _starts.resize(n + 1);
            _starts[0] = 0;
            for (uint32_t i = 0; i < n; i++) _starts[i + 1] = _starts[i] + (int64_t)lmap_member_at(f, 0, i)->length;
            _hgn = f;
        } catch (exception &e) {
            _openError = e.what();
        }
    });
    if (!_hgn) throw runtime_error(_openError.empty() ? "genome file of " + _entry->name + " failed to open" : _openError);
}

lmap_file *Genome::hgn() const {
    open();
    return _hgn;
}

uint32_t Genome::numSequences() const {
    open();
    return lmap_n_members(_hgn, 0);
}

const char *Genome::sequenceName(uint32_t i) const {
    open();
    return lmap_member_at(_hgn, 0, i)->name;
}

int64_t Genome::sequenceLength(uint32_t i) const {
    open();
    return _starts[i + 1] - _starts[i];
}

int64_t Genome::sequenceStart(uint32_t i) const {
    open();
    return _starts[i];
}

int64_t Genome::findSequence(const string &name) const {
    open();
    return lmap_member_by_name(_hgn, 0, name.c_str());
}

Alignment::Alignment(const string &path, size_t maxOpenFiles) : _path(path) {
    _store = Store::open(path, maxOpenFiles);
    _manifest = Manifest::parse(_store->read(MANIFEST_NAME), path);
    for (const GenomeEntry &e : _manifest.genomes) {
        unique_ptr<Genome> g(new Genome());
        g->_alignment = this;
        g->_entry = &e;
        _byName[e.name] = g.get();
        _genomes.push_back(move(g));
    }
    /* the roster lists parents before children (hal3Validate checks it) */
    for (auto &g : _genomes) {
        if (g->_entry->parent.empty()) continue;
        auto p = _byName.find(g->_entry->parent);
        if (p == _byName.end()) throw runtime_error("genome " + g->name() + " names unknown parent " + g->_entry->parent);
        g->_parent = p->second;
        g->_depth = p->second->_depth + 1;
        const_cast<Genome *>(p->second)->_children.push_back(g.get());
    }
    if (_genomes.empty() || _genomes[0]->_parent) throw runtime_error(_path + ": the root must be listed first");
}

Alignment::~Alignment() {
    for (auto &g : _genomes) {
        if (g->_hgn) lmap_close(g->_hgn);
        if (g->_dna) lmap_io_close(g->_dna);
    }
}

tb_file *Alignment::openDna(const Genome *g, bool shared) const {
    const GenomeEntry *e = _manifest.find(g->name());
    if (!e || e->dnaPath.empty()) throw runtime_error("genome " + g->name() + " has no DNA in this alignment");
    lmap_io *io = nullptr;
    if (shared) {
        call_once(g->_dnaOpened, [&]() {   /* nothing thrown out of call_once: see Genome::open */
            try {
                g->_dna = _store->openMember(e->dnaPath);
            } catch (exception &x) {
                g->_dnaError = x.what();
            }
        });
        if (!g->_dna) throw runtime_error(g->_dnaError.empty() ? "cannot read " + e->dnaPath + " of " + _path : g->_dnaError);
        io = lmap_io_slice(g->_dna, 0, lmap_io_size(g->_dna));
    } else {
        io = _store->openMember(e->dnaPath);
    }
    tb_file *f = io ? tb_open_io(io, 1) : nullptr;
    if (!f) {
        if (io) lmap_io_close(io);
        throw runtime_error("cannot read " + e->dnaPath + " of " + _path);
    }
    return f;
}

uint64_t Alignment::holdGenomeFiles(const vector<const Genome *> &genomes, int threads) const {
    for (const Genome *g : genomes) g->_hold = true;
    atomic<size_t> next(0);
    auto work = [&]() {
        for (size_t k; (k = next.fetch_add(1)) < genomes.size();) {
            try {
                genomes[k]->open();
            } catch (...) {   /* thrown again below, by the genome that failed */
            }
        }
    };
    vector<thread> pool;
    for (size_t t = 1; t < min((size_t)max(threads, 1), genomes.size()); t++) {
        try {
            pool.emplace_back(work);
        } catch (...) {   /* fewer threads */
            break;
        }
    }
    work();
    for (thread &t : pool) t.join();
    uint64_t bytes = 0;
    for (const Genome *g : genomes) {
        g->open();
        bytes += g->_held;
    }
    return bytes;
}

uint64_t Alignment::heldBytes() const {
    uint64_t bytes = 0;
    for (auto &g : _genomes) bytes += g->_held;
    return bytes;
}

const Genome *Alignment::genome(const string &name) const {
    auto i = _byName.find(name);
    return i == _byName.end() ? nullptr : i->second;
}

DnaReader::~DnaReader() {
    for (auto &d : _dna)
        if (d.second.f) tb_close(d.second.f);
}

void DnaReader::recycle() {
    for (auto &d : _dna)
        if (d.second.f && (d.second.fetches > FETCHES || d.second.bases > BASES)) {
            tb_close(d.second.f);
            d.second.f = nullptr;
        }
}

void DnaReader::fetch(const Genome *g, uint32_t seq, int64_t start, int64_t end, string &out, bool noMask) {
    Dna &d = _dna[g];
    if (!d.f) {
        d.f = _aln.openDna(g, true);
        d.fetches = d.bases = 0;
        if (d.index.empty())
            for (uint32_t i = 0; i < g->numSequences(); i++)
                d.index.push_back(i < tb_n_seqs(d.f) && !strcmp(tb_name(d.f, i), g->sequenceName(i)) ? (int64_t)i
                                                                                                   : tb_find(d.f, g->sequenceName(i)));
    }
    if (seq >= d.index.size() || d.index[seq] < 0)
        throw runtime_error("sequence " + string(seq < g->numSequences() ? g->sequenceName(seq) : "?") + " is not in the .2bit of " +
                            g->name());
    out.resize((size_t)(end - start));
    d.fetches++;
    d.bases += end - start;
    if (end > start && tb_fetch(d.f, (uint32_t)d.index[seq], start, end, &out[0], noMask ? TB_NOMASK : 0) != 0)
        throw runtime_error("cannot read DNA of " + g->name() + "." + g->sequenceName(seq));
}

void reverseComplement(string &s) {
    reverse(s.begin(), s.end());
    for (char &c : s) {
        switch (c) {
        case 'A': c = 'T'; break;
        case 'C': c = 'G'; break;
        case 'G': c = 'C'; break;
        case 'T': c = 'A'; break;
        case 'a': c = 't'; break;
        case 'c': c = 'g'; break;
        case 'g': c = 'c'; break;
        case 't': c = 'a'; break;
        default: break;
        }
    }
}

const Genome *lowestCommonAncestor(const Genome *a, const Genome *b) {
    while (a->depth() > b->depth()) a = a->parent();
    while (b->depth() > a->depth()) b = b->parent();
    while (a != b) {
        a = a->parent();
        b = b->parent();
    }
    return a;
}
}
