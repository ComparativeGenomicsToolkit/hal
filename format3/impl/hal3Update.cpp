/*
 * HAL format 3: changing an alignment's genomes.  See hal3Update.h.
 */
#include "hal3Update.h"
#include "hal3/hal3Writer.h"
#include "hal3Liftover.h"
#include "hal3Likelihood.h"
#include "hal3Walk.h"
#include "liftmap.h"
#include "twobit64.h"

#include <algorithm>
#include <cerrno>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <dirent.h>
#include <fcntl.h>
#include <functional>
#include <set>
#include <stdexcept>
#include <sys/stat.h>
#include <unistd.h>
#include <zlib.h>

using namespace std;

namespace hal3 {

namespace {

typedef vector<pair<string, int64_t>> SeqTable;
const map<string, string> NO_RENAMES;

struct LmapGuard {
    lmap_file *f = nullptr;
    ~LmapGuard() {
        if (f) lmap_close(f);
    }
};

lmap_file *openHgn(const Store &store, const string &member) {
    if (!store.has(member)) throw runtime_error(store.path() + " has no " + member);
    lmap_file *f = lmap_open_io(store.openMember(member), 1);
    if (!f) throw runtime_error("cannot read " + member + " of " + store.path());
    return f;
}

SeqTable table(lmap_file *f, int axis) {
    SeqTable t;
    for (uint32_t i = 0; i < lmap_n_members(f, axis); i++) {
        const lmap_member *m = lmap_member_at(f, axis, i);
        t.push_back({m->name, (int64_t)m->length});
    }
    return t;
}

string meta(lmap_file *f, const char *key) {
    const char *v = lmap_meta_get(f, key);
    return v ? v : "";
}

/* Does the genome file f fit genome `name` with parent `parent` ("" for the root)? */
bool fits(lmap_file *f, const string &name, const string &parent) {
    if (meta(f, "hal.genome") != name || meta(f, "hal.parent") != parent) return false;
    lmap_file_stats st;
    lmap_get_stats(f, &st);
    bool branch = st.runs > 0 || lmap_n_members(f, 1) > 0;
    return parent.empty() ? !branch : true;
}

typedef map<string, pair<bool, string>> MetaEdits;   /* hal.meta.KEY: set, or (false) removed */

/* x renamed by m, or x */
const string &renamed(const map<string, string> &m, const string &x) {
    auto it = m.find(x);
    return it == m.end() ? x : it->second;
}

SeqTable renamed(SeqTable t, const map<string, string> &m) {
    for (auto &s : t) s.first = renamed(m, s.first);
    return t;
}

/* Does f's axis b name a sequence that m renames? */
bool renamesParent(lmap_file *f, const map<string, string> &m) {
    if (m.empty()) return false;
    for (uint32_t i = 0; i < lmap_n_members(f, 1); i++)
        if (m.count(lmap_member_at(f, 1, i)->name)) return true;
    return false;
}

/* A .2bit at out holding the sequences of each of ins in turn, every base and mask as it
 * was, named names (one per sequence, in that order).  flags: tb_writer_open's. */
void writeDna(const vector<tb_file *> &ins, const vector<string> &names, const string &out, int flags, const string &what) {
    vector<const char *> p;
    for (const string &n : names) p.push_back(n.c_str());
    tb_writer *w = tb_writer_open(out.c_str(), p.data(), (uint32_t)p.size(), flags);
    if (!w) throw runtime_error("cannot write " + out + ": " + strerror(errno));
    vector<char> buf((size_t)1 << 24);
    bool ok = true;
    size_t written = 0;
    for (tb_file *t : ins)
        for (uint32_t i = 0; ok && i < tb_n_seqs(t); i++, written++) {
            const int64_t len = tb_length(t, i);
            ok = len >= 0 && tb_writer_begin(w) == 0;
            for (int64_t at = 0; ok && at < len; at += (int64_t)buf.size()) {
                const int64_t k = min<int64_t>((int64_t)buf.size(), len - at);
                ok = tb_fetch(t, i, at, at + k, buf.data(), 0) == 0 && tb_writer_append(w, buf.data(), (size_t)k) == 0;
            }
            ok = ok && tb_writer_end(w) == 0;
        }
    ok = ok && written == names.size();
    char err[256] = "";
    if (tb_writer_close(w, err, sizeof err) != 0 || !ok) throw runtime_error("cannot rewrite " + what + (*err ? string(": ") + err : ""));
}

/* A copy of the .2bit in (closed) at out with its sequences renamed by m: every base and
 * mask as it was, in the same version of the format. */
void renameDna(lmap_io *in, const map<string, string> &m, const string &out, const string &what) {
    unique_ptr<tb_file, void (*)(tb_file *)> t(tb_open_io(in, 1), tb_close);
    if (!t) {
        lmap_io_close(in);
        throw runtime_error("cannot read " + what);
    }
    vector<string> names;
    for (uint32_t i = 0; i < tb_n_seqs(t.get()); i++) names.push_back(renamed(m, tb_name(t.get(), i)));
    writeDna({t.get()}, names, out, tb_version(t.get()) == 0 ? TB_WRITE_V0 : 0, what);
}

/* A genome's .2bit (role "") or likelihoods anew at tmp, its sequences renamed by m;
 * false (and in left open) for a member that names none. */
bool renameFile(lmap_io *in, const string &role, const map<string, string> &m, const string &tmp, const string &what) {
    if (role.empty()) {
        renameDna(in, m, tmp, what);
        return true;
    }
    if (role != "lik") return false;
    unique_ptr<lmap_io, void (*)(lmap_io *)> own(in, lmap_io_close);
    renameLikSequences(in, what, m, tmp);
    return true;
}

/* Would the edits change genome file f's metadata? */
bool changesMeta(lmap_file *f, const MetaEdits &edits) {
    for (auto &kv : edits) {
        const char *v = lmap_meta_get(f, ("hal.meta." + kv.first).c_str());
        if (kv.second.first ? !v || kv.second.second != v : v != nullptr) return true;
    }
    return false;
}

/* Where runs of a genome file being written come from: the branch of genome file `file`
 * (or `runs` instead, in child order), its sequences numbered from aOffset in the new
 * file and its parent's from bOffset. */
struct HgnPart {
    lmap_file *file;
    const vector<lmap_hit> *runs;
    uint32_t aOffset, bOffset;
};

/* A genome file at out for genome `name` with parent `parent` ("" for the root, which
 * gets no parent sequences and no runs): sequences aTable, its parent's bTable, and the
 * runs of each part in turn, which must come in child order.  Its metadata: metaSrc's
 * but for the names, with edits to its hal.meta.* keys. */
void writeHgn(lmap_file *metaSrc, const string &name, const string &parent, const string &out, const SeqTable &aTable,
              const SeqTable &bTable, const vector<HgnPart> &parts, const MetaEdits *edits) {
    lmap_builder *b = lmap_builder_open(out.c_str(), HGN_PROFILE, 0, nullptr);
    if (!b) throw runtime_error("cannot write " + out);
    auto ok = [&](int rc) {
        if (rc < 0) {
            string e = lmap_builder_error(b);
            lmap_builder_abort(b);
            throw runtime_error(out + ": " + e);
        }
    };
    ok(lmap_builder_set_params(b, 8192, 1000000, LMAP_CODEC_DEFLATE));
    ok(lmap_builder_set_order(b, LMAP_ORDER_A));
    ok(lmap_builder_set_presorted(b, 1));
    for (uint32_t i = 0; i < lmap_meta_count(metaSrc); i++) {
        const char *k, *v;
        if (lmap_meta_at(metaSrc, i, &k, &v) != 0) continue;
        string key = k;
        if (key == "hal.genome" || key == "hal.parent" || key == "axis.a" || key == "axis.b") continue;
        if (edits && key.compare(0, 9, "hal.meta.") == 0 && edits->count(key.substr(9))) continue;
        ok(lmap_builder_set_meta(b, k, v));
    }
    if (edits)
        for (auto &kv : *edits)
            if (kv.second.first) ok(lmap_builder_set_meta(b, ("hal.meta." + kv.first).c_str(), kv.second.second.c_str()));
    ok(lmap_builder_set_meta(b, "axis.a", ("genome " + name).c_str()));
    ok(lmap_builder_set_meta(b, "hal.genome", name.c_str()));
    if (!parent.empty()) {
        ok(lmap_builder_set_meta(b, "axis.b", ("genome " + parent).c_str()));
        ok(lmap_builder_set_meta(b, "hal.parent", parent.c_str()));
    }
    for (const auto &s : aTable) ok(lmap_builder_add_member(b, 0, s.first.c_str(), (uint64_t)s.second));
    if (!parent.empty()) {
        for (const auto &s : bTable) ok(lmap_builder_add_member(b, 1, s.first.c_str(), (uint64_t)s.second));
        for (const HgnPart &p : parts) {
            if (p.runs) {
                for (const lmap_hit &h : *p.runs)
                    ok(lmap_builder_add_run(b, h.a_member + p.aOffset, h.b_member + p.bOffset, h.a, h.b, h.len, h.strand));
                continue;
            }
            for (uint32_t i = 0; i < lmap_n_members(p.file, 0); i++) {
                lmap_cursor *c = lmap_cursor_open(p.file, 0, i, nullptr, 0, 0);
                if (!c) ok(-1);
                lmap_hit h;
                int rc = lmap_cursor_seek(c, 0, (int64_t)lmap_member_at(p.file, 0, i)->length);
                while (rc == 0 && (rc = lmap_cursor_next(c, &h)) == 1) {
                    rc = lmap_builder_add_run(b, h.a_member + p.aOffset, h.b_member + p.bOffset, h.a, h.b, h.len, h.strand);
                    if (rc < 0) break;
                    rc = 0;
                }
                lmap_cursor_close(c);
                ok(rc);
            }
        }
    }
    lmap_build_stats st;
    if (lmap_builder_close(b, &st) != 0) throw runtime_error(out + ": " + st.error);
}

/* A copy of genome file src for genome `name` with parent `parent`: the names in its
 * metadata changed, and for the root ("" parent) its branch dropped.  runs: the branch's
 * runs instead of src's, in child order.  edits: changes to its hal.meta.* keys.
 * aNames, bNames: its own sequences' and its parent's renamed. */
void rewriteHgn(lmap_file *src, const string &name, const string &parent, const string &out,
                const vector<lmap_hit> *runs = nullptr, const MetaEdits *edits = nullptr,
                const map<string, string> *aNames = nullptr, const map<string, string> *bNames = nullptr) {
    writeHgn(src, name, parent, out, renamed(table(src, 0), aNames ? *aNames : NO_RENAMES),
             parent.empty() ? SeqTable() : renamed(table(src, 1), bNames ? *bNames : NO_RENAMES), {HgnPart{src, runs, 0, 0}},
             edits);
}

/* The runs of genome file f's branch, only the canonical copy of each parent base (see
 * Update::removeDupes); what was dropped goes to the log. */
vector<lmap_hit> canonicalRuns(lmap_file *f, const string &genome, vector<string> &log) {
    vector<lmap_hit> runs;
    vector<int64_t> starts;
    int64_t at = 0, before = 0, after = 0;
    for (uint32_t i = 0; i < lmap_n_members(f, 0); i++) {
        starts.push_back(at);
        int64_t len = (int64_t)lmap_member_at(f, 0, i)->length;
        at += len;
        unique_ptr<lmap_cursor, void (*)(lmap_cursor *)> c(lmap_cursor_open(f, 0, i, nullptr, 0, 0), lmap_cursor_close);
        if (!c) throw runtime_error("cannot read the genome file of " + genome);
        lmap_hit h;
        int rc = lmap_cursor_seek(c.get(), 0, len);
        while (rc == 0 && (rc = lmap_cursor_next(c.get(), &h)) == 1) {
            rc = 0;
            runs.push_back(h);
            before += h.len;
        }
        if (rc != 0) throw runtime_error("cannot read the genome file of " + genome);
    }
    size_t nBefore = runs.size();
    keepCanonical(runs, starts);
    for (const lmap_hit &h : runs) after += h.len;
    log.push_back("kept the canonical copy of each parent base in " + genome + ": " + to_string(before - after) + " of " +
                  to_string(before) + " aligned bases now unaligned (" + to_string(nBefore) + " runs, now " +
                  to_string(runs.size()) + ")");
    return runs;
}

/* A scratch directory beside path, removed with its contents. */
struct ScratchDir {
    string dir;
    explicit ScratchDir(const string &path) : dir(path + ".update-tmp") {
        if (mkdir(dir.c_str(), 0777) != 0)
            throw runtime_error("cannot create " + dir + (errno == EEXIST ? " (left by an interrupted update? remove it)" : ""));
    }
    ~ScratchDir() {
        for (const string &f : files) unlink(f.c_str());
        rmdir(dir.c_str());
    }
    string file(const string &stem) {
        files.push_back(dir + "/" + stem);
        return files.back();
    }
    vector<string> files;
};

/* A directory's entries on disk (best effort: an error leaves them to the system). */
void syncDir(const string &dir) {
    int fd = open(dir.c_str(), O_RDONLY | O_DIRECTORY);
    if (fd < 0) return;
    fsync(fd);
    close(fd);
}
}

lmap_io *Update::openSource(const Source &s) {
    if (s.store) return s.store->openMember(s.member);
    lmap_io *io = lmap_io_open_file(s.member.c_str());
    if (!io) throw runtime_error("cannot read " + s.member + ": " + strerror(errno));
    return io;
}

bool Update::sourceExists(const Source &s) { return s.store ? s.store->has(s.member) : access(s.member.c_str(), R_OK) == 0; }

/* ---------------------------------------------------------------- the model */

Update::Update(const string &path) : _path(path) {
    _in = Store::open(path);
    _manifest = Manifest::parse(_in->read(MANIFEST_NAME), path);
    _meta = _manifest.meta;
    for (const GenomeEntry &e : _manifest.genomes) {
        Node n;
        n.name = e.name;
        n.parent = e.parent;
        n.branchLength = e.branchLength;
        n.hgn = Source{_in.get(), e.hgnPath};
        n.dna = Source{_in.get(), e.dnaPath};
        for (const MemberRef &m : e.members) n.members[m.role] = Source{_in.get(), m.path};
        _nodes[e.name] = n;
        if (e.parent.empty()) _root = e.name;
    }
    for (const GenomeEntry &e : _manifest.genomes)
        if (!e.parent.empty()) need(e.parent).children.push_back(e.name);
}

Update::~Update() {}

Update::Node &Update::need(const string &name) {
    auto it = _nodes.find(name);
    if (it == _nodes.end()) throw runtime_error("no genome " + name + " in the alignment being updated");
    return it->second;
}

void Update::changedBelow(const string &genome) {
    for (string x = genome; !x.empty();) {
        auto it = _nodes.find(x);
        if (it == _nodes.end()) break;
        _changedBelow.insert(x);
        x = it->second.parent;
    }
}

void Update::detach(const string &name) {
    Node &n = need(name);
    auto p = _nodes.find(n.parent);
    if (p != _nodes.end()) {
        auto &ch = p->second.children;
        ch.erase(std::remove(ch.begin(), ch.end(), name), ch.end());
    }
}

void Update::dropSubtree(const string &name) {
    vector<string> children = need(name).children;
    for (const string &c : children) dropSubtree(c);
    _nodes.erase(name);
}

void Update::remove(const vector<string> &genomes) {
    for (const string &g : genomes) {
        changedBelow(need(g).parent);
        detach(g);
        _nodes.erase(g);
        if (g == _root) _root.clear();
        _treeChanged = _branchesChanged = true;
        _log.push_back("removed " + g);
    }
}

void Update::prune(const string &genome) {
    changedBelow(need(genome).parent);
    detach(genome);
    size_t before = _nodes.size();
    dropSubtree(genome);
    if (_nodes.find(_root) == _nodes.end()) _root.clear();
    _treeChanged = _branchesChanged = true;
    _log.push_back("pruned " + genome + " (" + to_string(before - _nodes.size()) + " genomes)");
}

void Update::extract(const string &genome) {
    Node &g = need(genome);
    set<string> keepSet;
    vector<string> stack{genome};
    while (!stack.empty()) {
        string n = stack.back();
        stack.pop_back();
        keepSet.insert(n);
        for (const string &c : need(n).children) stack.push_back(c);
    }
    size_t before = _nodes.size();
    for (auto it = _nodes.begin(); it != _nodes.end();) it = keepSet.count(it->first) ? next(it) : _nodes.erase(it);
    g.parent.clear();
    g.branchLength = -1;
    _root = genome;
    _treeChanged = _branchesChanged = true;
    _log.push_back("extracted the subtree of " + genome + " (" + to_string(_nodes.size()) + " genomes kept, " +
                   to_string(before - _nodes.size()) + " removed)");
}

void Update::keep(const vector<string> &genomes) {
    if (genomes.empty()) throw runtime_error("--keep needs genomes");
    auto path = [&](const string &g) {   /* g, its parent, ... up to the root */
        vector<string> p;
        for (string x = g; !x.empty(); x = need(x).parent) {
            p.push_back(x);
            if (_nodes.find(need(x).parent) == _nodes.end()) break;
        }
        return p;
    };
    vector<string> first = path(genomes[0]);
    string lca = genomes[0];
    for (const string &g : genomes) {
        vector<string> p = path(g);
        set<string> ps(p.begin(), p.end());
        auto it = find_if(first.begin(), first.end(), [&](const string &x) { return ps.count(x) > 0; });
        if (it == first.end()) throw runtime_error("--keep: " + g + " is not in the same tree as " + genomes[0]);
        if (find(first.begin(), first.end(), lca) < it) lca = *it;
    }
    set<string> keepSet;
    for (const string &g : genomes)
        for (const string &x : path(g)) {
            keepSet.insert(x);
            if (x == lca) break;
        }
    size_t before = _nodes.size();
    for (auto it = _nodes.begin(); it != _nodes.end();) it = keepSet.count(it->first) ? next(it) : _nodes.erase(it);
    vector<string> lost;
    for (auto &n : _nodes) {
        auto &ch = n.second.children;
        size_t had = ch.size();
        ch.erase(std::remove_if(ch.begin(), ch.end(), [&](const string &c) { return !keepSet.count(c); }), ch.end());
        if (ch.size() != had) lost.push_back(n.first);
    }
    Node &root = need(lca);
    root.parent.clear();
    root.branchLength = -1;
    _root = lca;
    for (const string &g : lost) changedBelow(g);
    _treeChanged = _branchesChanged = true;
    _log.push_back("kept " + to_string(_nodes.size()) + " genomes (the spanning tree of " + to_string(genomes.size()) +
                   ", rooted at " + lca + "), removed " + to_string(before - _nodes.size()));
}

void Update::graft(const string &donorPath) {
    _donors.push_back(Store::open(donorPath));
    const Store *d = _donors.back().get();
    Manifest m = Manifest::parse(d->read(MANIFEST_NAME), donorPath);
    if (m.genomes.empty()) throw runtime_error(donorPath + " has no genomes");
    const string &r = m.genomes[0].name;
    need(r);
    int added = 0;
    for (size_t i = 1; i < m.genomes.size(); i++) {
        const GenomeEntry &e = m.genomes[i];
        if (_nodes.count(e.name)) throw runtime_error("--graft: genome " + e.name + " of " + donorPath + " is already here");
        Node n;
        n.name = e.name;
        n.parent = e.parent;
        n.branchLength = e.branchLength;
        n.hgn = Source{d, e.hgnPath};
        n.dna = Source{d, e.dnaPath};
        for (const MemberRef &mr : e.members) n.members[mr.role] = Source{d, mr.path};
        _nodes[e.name] = n;
        need(e.parent).children.push_back(e.name);
        added++;
    }
    changedBelow(r);
    _treeChanged = _branchesChanged = true;
    _log.push_back("grafted " + to_string(added) + " genomes of " + donorPath + " below " + r);
}

void Update::replace(const string &donorPath, const vector<string> &genomes) {
    _donors.push_back(Store::open(donorPath));
    const Store *d = _donors.back().get();
    Manifest m = Manifest::parse(d->read(MANIFEST_NAME), donorPath);
    for (const string &g : genomes) {
        Node &n = need(g);
        const GenomeEntry *e = m.find(g);
        if (!e) throw runtime_error("--replace: " + donorPath + " has no genome " + g);
        if (e->parent.empty() && !n.parent.empty())
            throw runtime_error("--replace: " + g + " is the root of " + donorPath + ", so its file has no branch to put it below " +
                                n.parent);
        changedBelow(g);   /* its likelihoods come from the donor's subtree now */
        if (n.removeDupes) _log.push_back("--removeDupes does not apply to the replacement of " + g);
        if (!n.meta.empty()) _log.push_back("metadata set for " + g + " before it was replaced does not apply");
        if (!n.seqNames.empty()) _log.push_back("sequences of " + g + " renamed before it was replaced keep the donor's names");
        n.removeDupes = false;
        n.meta.clear();
        n.seqNames.clear();
        n.hgn = Source{d, e->hgnPath};
        n.dna = Source{d, e->dnaPath};
        for (auto &kv : n.members)
            if (!e->member(kv.first)) _log.push_back("dropped the " + kv.first + " member of " + g + " (" + donorPath + " has none)");
        n.members.clear();
        for (const MemberRef &mr : e->members) n.members[mr.role] = Source{d, mr.path};
        _branchesChanged = true;
        if (e->parent != n.parent) {
            /* the donor places it elsewhere: move it there */
            detach(g);
            n.parent = e->parent;
            auto p = _nodes.find(e->parent);
            if (p != _nodes.end()) p->second.children.push_back(g);
            changedBelow(e->parent);
            _treeChanged = true;
        }
        if (e->branchLength != n.branchLength) _treeChanged = true;
        n.branchLength = e->branchLength;
        _log.push_back("replaced " + g + " from " + donorPath);
    }
}

void Update::rename(const string &from, const string &to) {
    if (_nodes.count(to)) throw runtime_error("--rename: there is already a genome " + to);
    Node n = need(from);
    detach(from);
    _nodes.erase(from);
    n.name = to;
    auto p = _nodes.find(n.parent);
    if (p != _nodes.end()) p->second.children.push_back(to);
    for (const string &c : n.children)
        if (_nodes.count(c)) _nodes[c].parent = to;
    _nodes[to] = n;
    if (_root == from) _root = to;
    if (_changedBelow.erase(from)) _changedBelow.insert(to);
    _treeChanged = true;
    _log.push_back("renamed " + from + " to " + to);
}

void Update::removeDupes(const string &genome) {
    Node &n = need(genome);
    if (n.parent.empty()) throw runtime_error("--removeDupes: " + genome + " is the root");
    n.removeDupes = true;
    changedBelow(n.parent);
    _branchesChanged = true;
    _log.push_back("only the canonical copy of each parent base will stay aligned in " + genome);
}

void Update::setMeta(const string &key, const string &value) {
    if (key.empty()) throw runtime_error("--meta: an empty key");
    _meta[key] = value;
    _log.push_back("set the metadata " + key);
}

void Update::unsetMeta(const string &key) {
    if (!_meta.erase(key)) throw runtime_error("--unsetMeta: the alignment has no metadata " + key);
    _log.push_back("removed the metadata " + key);
}

void Update::setGenomeMeta(const string &genome, const string &key, const string &value) {
    if (key.empty()) throw runtime_error("--genomeMeta: an empty key");
    need(genome).meta[key] = {true, value};
    _log.push_back("set the metadata " + key + " of " + genome);
}

void Update::unsetGenomeMeta(const string &genome, const string &key) {
    Node &n = need(genome);
    auto it = n.meta.find(key);
    bool has = it != n.meta.end() ? it->second.first : false;
    if (it == n.meta.end()) {
        LmapGuard f;
        f.f = openHgn(*n.hgn.store, n.hgn.member);
        has = lmap_meta_get(f.f, ("hal.meta." + key).c_str()) != nullptr;
    }
    if (!has) throw runtime_error("--unsetGenomeMeta: " + genome + " has no metadata " + key);
    n.meta[key] = {false, ""};
    _log.push_back("removed the metadata " + key + " of " + genome);
}

void Update::renameSequences(const string &genome, const vector<pair<string, string>> &renames) {
    Node &n = need(genome);
    LmapGuard f;
    f.f = openHgn(*n.hgn.store, n.hgn.member);
    const SeqTable t = table(f.f, 0);
    vector<string> now;   /* the names so far in this update */
    map<string, size_t> at;
    for (size_t i = 0; i < t.size(); i++) {
        now.push_back(renamed(n.seqNames, t[i].first));
        at[now.back()] = i;
    }
    vector<string> next = now;
    for (auto &r : renames) {
        auto it = at.find(r.first);
        if (it == at.end()) throw runtime_error("--renameSequences: " + genome + " has no sequence " + r.first);
        if (r.second.empty()) throw runtime_error("--renameSequences: an empty name for " + r.first);
        /* names are fields in BED, MAF, FASTA headers and chrom.sizes, and a .2bit holds 255 bytes */
        if (r.second.size() > 255) throw runtime_error("--renameSequences: the new name for " + r.first + " is over 255 characters");
        for (unsigned char c : r.second)
            if (c <= ' ' || c == 0x7f)
                throw runtime_error("--renameSequences: the new name for " + r.first + " has a space or control character");
        next[it->second] = r.second;
    }
    set<string> seen;
    for (const string &x : next)
        if (!seen.insert(x).second) throw runtime_error("--renameSequences: " + genome + " would have two sequences named " + x);
    n.seqNames.clear();
    for (size_t i = 0; i < t.size(); i++)
        if (next[i] != t[i].first) n.seqNames[t[i].first] = next[i];
    _log.push_back("renamed " + to_string(renames.size()) + " sequence" + (renames.size() == 1 ? "" : "s") + " of " + genome);
}

void Update::setBranchLength(const string &genome, double length) {
    Node &n = need(genome);
    if (n.parent.empty()) throw runtime_error("--branchLength: " + genome + " is the root");
    if (length != n.branchLength) {
        changedBelow(n.parent);
        _treeChanged = _branchesChanged = true;
    }
    n.branchLength = length;
    _log.push_back("branch length of " + genome + " set to " + fmtLength(length));
}

void Update::setMember(const string &genome, const string &role, const string &file) {
    if (!validMemberRole(role)) throw runtime_error("bad member role '" + role + "' (lower-case letters, digits and _)");
    need(genome).members[role] = Source{nullptr, file};
    _log.push_back("set the " + role + " member of " + genome + " from " + file);
}

void Update::dropMember(const string &genome, const string &role) {
    if (need(genome).members.erase(role)) _log.push_back("dropped the " + role + " member of " + genome);
}

void Update::setDna(const string &genome, const string &file) {
    need(genome).dna = Source{nullptr, file};
    _log.push_back("set the DNA of " + genome + " from " + file);
}

vector<string> Update::preorder() const {
    vector<string> out, stack;
    if (!_root.empty()) stack.push_back(_root);
    while (!stack.empty()) {
        string g = stack.back();
        stack.pop_back();
        out.push_back(g);
        const Node &n = _nodes.at(g);
        for (auto c = n.children.rbegin(); c != n.children.rend(); ++c)
            if (_nodes.count(*c)) stack.push_back(*c);
    }
    return out;
}

string Update::newick() const {
    function<string(const string &)> rec = [&](const string &g) -> string {
        const Node &n = _nodes.at(g);
        string s;
        vector<string> kids;
        for (const string &c : n.children)
            if (_nodes.count(c)) kids.push_back(rec(c));
        if (!kids.empty()) {
            s = "(";
            for (size_t i = 0; i < kids.size(); i++) s += (i ? "," : "") + kids[i];
            s += ")";
        }
        s += quoteNewick(g);
        if (!n.parent.empty() && n.branchLength >= 0) s += ":" + fmtLength(n.branchLength);
        return s;
    };
    return rec(_root) + ";";
}

/* ---------------------------------------------------------------- checking */

vector<string> Update::check() {
    vector<string> problems;
    vector<string> roots;
    for (auto &kv : _nodes)
        if (kv.second.parent.empty()) roots.push_back(kv.first);
    if (roots.size() != 1) {
        string r;
        for (const string &x : roots) r += " " + x;
        problems.push_back(roots.empty() ? "no root" : "more than one root:" + r);
        return problems;
    }
    _root = roots[0];
    vector<string> order = preorder();
    if (order.size() != _nodes.size()) {
        for (auto &kv : _nodes)
            if (find(order.begin(), order.end(), kv.first) == order.end())
                problems.push_back(kv.first + ": its parent " + kv.second.parent + " is not in the result");
        return problems;
    }
    /* each genome's parent table against its parent's own table */
    map<string, SeqTable> own;
    for (const string &g : order) {
        const Node &n = _nodes.at(g);
        LmapGuard f;
        try {
            f.f = openHgn(*n.hgn.store, n.hgn.member);
        } catch (exception &e) {
            problems.push_back(g + ": " + e.what());
            continue;
        }
        own[g] = renamed(table(f.f, 0), n.seqNames);
        if (n.parent.empty()) continue;
        if (!own.count(n.parent)) continue;   /* the parent's own file failed: reported already */
        if (renamed(table(f.f, 1), _nodes.at(n.parent).seqNames) != own[n.parent]) {
            if (lmap_n_members(f.f, 1) == 0)
                problems.push_back(g + ": its genome file has no branch (it was a root), so it cannot go below " + n.parent);
            else
                problems.push_back(g + ": its genome file maps it to a parent whose sequences are not " + n.parent + "'s");
        }
    }
    /* DNA against the sequence table */
    for (const string &g : order) {
        const Node &n = _nodes.at(g);
        if (n.dna.member.empty() || !own.count(g)) continue;
        if (!sourceExists(n.dna)) {
            problems.push_back(g + ": " + n.dna.member + " is missing");
            continue;
        }
        lmap_io *io = openSource(n.dna);
        tb_file *t = tb_open_io(io, 1);
        if (!t) {
            lmap_io_close(io);
            problems.push_back(g + ": cannot read " + n.dna.member);
            continue;
        }
        const SeqTable &st = own[g];
        bool same = tb_n_seqs(t) == st.size();
        for (uint32_t i = 0; same && i < st.size(); i++)
            same = st[i].first == renamed(n.seqNames, tb_name(t, i)) && tb_length(t, i) == st[i].second;
        tb_close(t);
        if (!same) problems.push_back(g + ": its DNA does not match its sequence table");
    }
    /* members: there; likelihoods for the genome's own sequences */
    for (const string &g : order) {
        const Node &n = _nodes.at(g);
        for (auto &kv : n.members) {
            if (!sourceExists(kv.second)) {
                problems.push_back(g + ": its " + kv.first + " member " + kv.second.member + " is missing");
                continue;
            }
            if (kv.first == "lik" && n.dna.member.empty()) problems.push_back(g + ": has likelihoods but no DNA (they are relative to its bases)");
            if (kv.first != "lik" || !own.count(g)) continue;
            try {
                unique_ptr<LikFile> lf = LikFile::open(openSource(kv.second), true, kv.second.member);
                const SeqTable &st = own[g];
                bool same = lf->numSequences() == st.size();
                for (uint32_t i = 0; same && i < st.size(); i++)
                    same = renamed(n.seqNames, lf->sequenceName(i)) == st[i].first && lf->sequenceLength(i) == st[i].second;
                if (!same) problems.push_back(g + ": its likelihoods are not for its sequences");
            } catch (exception &e) {
                problems.push_back(g + ": " + e.what());
            }
        }
    }
    set<string> paths;
    for (const NamedFile &f : finalManifest().files())
        if (!paths.insert(f.path).second) problems.push_back(f.path + " would be named twice");
    if (problems.empty()) staleNotes();
    return problems;
}

void Update::staleNotes() {
    for (const string &g : preorder()) {
        const Node &n = _nodes.at(g);
        auto it = n.members.find("lik");
        if (it == n.members.end()) continue;
        string kind;
        try {
            kind = LikFile::open(openSource(it->second), true, it->second.member)->meta("kind");
        } catch (exception &) {
            continue;   /* check() reported it */
        }
        if (kind == "subtree" && _changedBelow.count(g))
            _log.push_back("note: the subtree likelihoods of " + g + " are out of date (the alignment below it changed)");
        else if (kind == "posterior" && _branchesChanged)
            _log.push_back("note: the posterior likelihoods of " + g + " are out of date (the tree changed)");
    }
}

/* ---------------------------------------------------------------- writing */

Manifest Update::finalManifest() const {
    Manifest m;
    m.newick = _treeChanged ? newick() : _manifest.newick;
    m.meta = _meta;
    for (const string &g : preorder()) {
        const Node &n = _nodes.at(g);
        GenomeEntry e;
        e.name = g;
        e.parent = n.parent;
        e.branchLength = n.parent.empty() ? -1 : n.branchLength;
        e.hgnPath = "genomes/" + genomeFileStem(g) + ".hgn";
        if (!n.dna.member.empty()) e.dnaPath = "genomes/" + genomeFileStem(g) + ".2bit";
        for (auto &kv : n.members) {
            MemberRef mr;
            mr.role = kv.first;
            mr.path = "genomes/" + genomeFileStem(g) + memberExtension(kv.first);
            e.members.push_back(mr);
        }
        m.genomes.push_back(e);
    }
    return m;
}

namespace {
string problemsText(const vector<string> &p) {
    string s = "the result would not be a valid alignment:";
    for (const string &x : p) s += "\n  " + x;
    return s;
}
}

void Update::write(const string &out, bool directory) {
    vector<string> p = check();
    if (!p.empty()) throw runtime_error(problemsText(p));
    struct stat st;
    if (stat(out.c_str(), &st) == 0) throw runtime_error(out + " already exists");
    Manifest m = finalManifest();
    ScratchDir scratch(out);
    unique_ptr<PackWriter> w;
    if (directory) {
        for (const string &d : {out, out + "/genomes"})
            if (mkdir(d.c_str(), 0777) != 0) throw runtime_error("cannot create " + d + ": " + strerror(errno));
    } else {
        w = PackWriter::create(out);
    }
    auto put = [&](const string &member, lmap_io *io, uint64_t *bytes) -> uint32_t {
        if (w) {
            *bytes = (uint64_t)lmap_io_size(io);
            return w->putIo(member, io);
        }
        return copyToFile(io, out + "/" + member, bytes);
    };
    for (GenomeEntry &e : m.genomes) {
        const Node &n = _nodes.at(e.name);
        LmapGuard f;
        f.f = openHgn(*n.hgn.store, n.hgn.member);
        SeqTable t = table(f.f, 0);
        e.numSequences = t.size();
        e.length = 0;
        for (auto &s : t) e.length += (uint64_t)s.second;
        const map<string, string> &pnames = e.parent.empty() ? NO_RENAMES : _nodes.at(e.parent).seqNames;
        lmap_io *io;
        if (!n.removeDupes && n.seqNames.empty() && !renamesParent(f.f, pnames) && !changesMeta(f.f, n.meta) &&
            fits(f.f, e.name, e.parent)) {
            io = n.hgn.store->openMember(n.hgn.member);
        } else {
            string tmp = scratch.file(genomeFileStem(e.name) + ".hgn");
            vector<lmap_hit> runs;
            if (n.removeDupes && !e.parent.empty()) runs = canonicalRuns(f.f, e.name, _log);
            rewriteHgn(f.f, e.name, e.parent, tmp, n.removeDupes ? &runs : nullptr, &n.meta, &n.seqNames, &pnames);
            io = lmap_io_open_file(tmp.c_str());
            _log.push_back("rewrote the genome file of " + e.name);
        }
        e.hgnCrc = put(e.hgnPath, io, &e.hgnBytes);
        lmap_io_close(io);
        /* the DNA and members: copied, or with renamed sequences anew */
        auto copy = [&](const Source &src, const string &role, const string &path, uint64_t *bytes) {
            string tmp = scratch.file(genomeFileStem(e.name) + (role.empty() ? ".2bit" : memberExtension(role)));
            lmap_io *in = openSource(src);
            if (!n.seqNames.empty() && renameFile(in, role, n.seqNames, tmp, src.member)) {
                in = lmap_io_open_file(tmp.c_str());
                _log.push_back("rewrote the " + (role.empty() ? string("DNA") : role + " member") + " of " + e.name);
            }
            uint32_t crc = put(path, in, bytes);
            lmap_io_close(in);
            return crc;
        };
        if (!e.dnaPath.empty()) e.dnaCrc = copy(n.dna, "", e.dnaPath, &e.dnaBytes);
        for (MemberRef &mr : e.members) mr.crc = copy(n.members.at(mr.role), mr.role, mr.path, &mr.bytes);
    }
    if (w) {
        w->putBytes(MANIFEST_NAME, m.text());
        w->commit();
    } else {
        m.write(out + "/" + MANIFEST_NAME);
    }
}

void Update::writeInPlace() {
    vector<string> p = check();
    if (!p.empty()) throw runtime_error(problemsText(p));
    Manifest m = finalManifest();
    ScratchDir scratch(_path);
    /* what each member was in the input, to leave unchanged members alone */
    map<string, NamedFile> before;
    for (const NamedFile &f : _manifest.files()) before[f.path] = f;
    map<string, const GenomeEntry *> oldEntry;
    for (const GenomeEntry &e : _manifest.genomes) oldEntry[e.name] = &e;
    unique_ptr<PackWriter> w;
    if (_in->isPack()) w = PackWriter::update(_path);
    /* Where members go.  A pack commits everything at once, and its members take their plain
     * paths (finalManifest's).  A directory commits by renaming the manifest, so until then
     * nothing the input names may change: a member kept as it is keeps its path, and a new
     * file goes to its plain path if the input does not name it, else to
     * genomes/<stem>~2<ext>, ~3, ...  ('~' is in no file stem, so these never meet another
     * genome's paths.)  role: "hgn", "" for the DNA, or a member's role. */
    auto keptPath = [&](const string &genome, const string &role, const string &plainPath) -> string {
        if (w) return plainPath;
        auto it = oldEntry.find(genome);
        if (it == oldEntry.end()) return "";
        if (role == "hgn") return it->second->hgnPath;
        if (role.empty()) return it->second->dnaPath;
        const MemberRef *mr = it->second->member(role);
        return mr ? mr->path : "";
    };
    auto freshPath = [&](const string &plainPath) -> string {
        if (w || !before.count(plainPath)) return plainPath;
        const size_t dot = plainPath.rfind('.');   /* the extension's: a stem's dots come before it */
        for (int k = 2;; k++) {
            string p = plainPath.substr(0, dot) + "~" + to_string(k) + plainPath.substr(dot);
            if (!before.count(p)) return p;
        }
    };
    vector<pair<string, string>> renames;   /* directory: temp file -> member path */
    auto put = [&](const string &member, lmap_io *io, uint64_t *bytes) -> uint32_t {
        if (w) {
            *bytes = (uint64_t)lmap_io_size(io);
            return w->putIo(member, io);
        }
        string tmp = scratch.file(to_string(renames.size()) + ".new");
        uint32_t c = copyToFile(io, tmp, bytes, true);
        renames.push_back({tmp, _path + "/" + member});
        return c;
    };
    /* a file that is only copied (DNA, members): as it is, under a new name, or anew --
     * or, for a genome whose sequences are renamed, rewritten with the new names.  path:
     * its plain path, set to where it goes */
    auto plain = [&](const Source &src, string &path, uint64_t *bytes, uint32_t *crc, const string &role,
                     const Node &n, const string &genome) {
        if (!n.seqNames.empty()) {
            string tmp = scratch.file(genomeFileStem(genome) + (role.empty() ? ".2bit" : memberExtension(role)));
            lmap_io *in = openSource(src);
            if (renameFile(in, role, n.seqNames, tmp, src.member)) {
                in = lmap_io_open_file(tmp.c_str());
                path = freshPath(path);
                *crc = put(path, in, bytes);
                lmap_io_close(in);
                _log.push_back("rewrote the " + (role.empty() ? string("DNA") : role + " member") + " of " + genome);
                return;
            }
            lmap_io_close(in);
        }
        bool input = src.store == _in.get();
        const string keep = keptPath(genome, role, path);
        auto was = before.find(keep);
        auto from = input ? before.find(src.member) : before.end();
        if (input && src.member == keep && was != before.end()) {
            path = keep;
            *bytes = was->second.bytes;
            *crc = was->second.crc;
        } else if (w && from != before.end()) {
            w->link(src.member, path);
            *bytes = from->second.bytes;
            *crc = from->second.crc;
        } else {
            path = freshPath(path);
            lmap_io *io = openSource(src);
            *crc = put(path, io, bytes);
            lmap_io_close(io);
        }
    };
    for (GenomeEntry &e : m.genomes) {
        const Node &n = _nodes.at(e.name);
        LmapGuard f;
        f.f = openHgn(*n.hgn.store, n.hgn.member);
        SeqTable t = table(f.f, 0);
        e.numSequences = t.size();
        e.length = 0;
        for (auto &s : t) e.length += (uint64_t)s.second;
        const map<string, string> &pnames = e.parent.empty() ? NO_RENAMES : _nodes.at(e.parent).seqNames;
        bool fit = !n.removeDupes && n.seqNames.empty() && !renamesParent(f.f, pnames) && !changesMeta(f.f, n.meta) &&
                   fits(f.f, e.name, e.parent);
        /* unchanged: the input's own member, under its own name, as it is */
        const string keep = keptPath(e.name, "hgn", e.hgnPath);
        auto was = before.find(keep);
        auto from = before.find(n.hgn.member);
        if (fit && n.hgn.store == _in.get() && n.hgn.member == keep && was != before.end()) {
            e.hgnPath = keep;
            e.hgnBytes = was->second.bytes;
            e.hgnCrc = was->second.crc;
        } else if (w && fit && n.hgn.store == _in.get() && from != before.end()) {
            w->link(n.hgn.member, e.hgnPath);
            e.hgnBytes = from->second.bytes;
            e.hgnCrc = from->second.crc;
        } else {
            lmap_io *io;
            if (fit) {
                io = n.hgn.store->openMember(n.hgn.member);
            } else {
                string tmp = scratch.file(genomeFileStem(e.name) + ".hgn");
                vector<lmap_hit> runs;
                if (n.removeDupes && !e.parent.empty()) runs = canonicalRuns(f.f, e.name, _log);
                rewriteHgn(f.f, e.name, e.parent, tmp, n.removeDupes ? &runs : nullptr, &n.meta, &n.seqNames, &pnames);
                io = lmap_io_open_file(tmp.c_str());
                _log.push_back("rewrote the genome file of " + e.name);
            }
            e.hgnPath = freshPath(e.hgnPath);
            e.hgnCrc = put(e.hgnPath, io, &e.hgnBytes);
            lmap_io_close(io);
        }
        if (!e.dnaPath.empty()) plain(n.dna, e.dnaPath, &e.dnaBytes, &e.dnaCrc, "", n, e.name);
        for (MemberRef &mr : e.members) plain(n.members.at(mr.role), mr.path, &mr.bytes, &mr.crc, mr.role, n, e.name);
    }
    set<string> finalMembers{MANIFEST_NAME};
    for (const NamedFile &f : m.files()) finalMembers.insert(f.path);
    if (w) {
        for (const string &member : w->members())
            if (!finalMembers.count(member)) w->remove(member);
        w->putBytes(MANIFEST_NAME, m.text());
        w->commit();
        return;
    }
    /* A directory: the new files into place, under paths the input does not name (so the
     * input is still whole), then the manifest -- its rename is the commit -- then what is no
     * longer named, which includes what an interrupted update left.  A failure before the
     * commit takes the new files away again. */
    vector<string> placed;
    try {
        for (auto &r : renames) {
            if (::rename(r.first.c_str(), r.second.c_str()) != 0)
                throw runtime_error("cannot rename " + r.first + " to " + r.second + ": " + strerror(errno));
            placed.push_back(r.second);
        }
        syncDir(_path + "/genomes");
        m.write(_path + "/" + MANIFEST_NAME);
    } catch (...) {
        for (const string &f : placed) unlink(f.c_str());
        throw;
    }
    syncDir(_path);
    for (const string &member : _in->members())
        if (!finalMembers.count(member)) unlink((_path + "/" + member).c_str());
}

/* ---------------------------------------------------------------- union */

namespace {

/* A genome of a union, as one input holds it: its entry, its sequences as that input
 * names them, and where they start among the result's. */
struct UnionPart {
    size_t input;
    const GenomeEntry *e;
    SeqTable seqs;
    uint32_t offset;
};

struct UnionGenome {
    string name, parent;
    double branchLength = -1;
    bool dna = false;
    vector<string> children;
    vector<UnionPart> parts;   /* in input order */
    SeqTable seqs;             /* the result's */

    const UnionPart *part(size_t input) const {
        for (const UnionPart &p : parts)
            if (p.input == input) return &p;
        return nullptr;
    }
};

/* What a genome's files came to. */
struct UnionFiles {
    string hgnFile, dnaFile;
    uint64_t hgnBytes = 0, dnaBytes = 0;
    uint32_t hgnCrc = 0, dnaCrc = 0;
    vector<string> log;
};

/* genome file f's own metadata: its hal.meta.* keys */
map<string, string> genomeMeta(lmap_file *f) {
    map<string, string> m;
    for (uint32_t i = 0; i < lmap_meta_count(f); i++) {
        const char *k, *v;
        if (lmap_meta_at(f, i, &k, &v) == 0 && strncmp(k, "hal.meta.", 9) == 0) m[k + 9] = v;
    }
    return m;
}

/* Remove every file in dir, then dir (best effort). */
void removeFlatDir(const string &dir) {
    if (DIR *d = opendir(dir.c_str())) {
        while (struct dirent *de = readdir(d))
            if (strcmp(de->d_name, ".") != 0 && strcmp(de->d_name, "..") != 0) unlink((dir + "/" + de->d_name).c_str());
        closedir(d);
    }
    rmdir(dir.c_str());
}
}

vector<string> unionAlignments(const vector<string> &inputs, const string &out, const UnionOptions &opts) {
    if (inputs.empty()) throw runtime_error("nothing to join");
    struct stat sb;
    if (stat(out.c_str(), &sb) == 0) throw runtime_error(out + " already exists");
    vector<unique_ptr<Store>> stores;
    vector<Manifest> manifests;
    for (const string &p : inputs) {
        stores.push_back(Store::open(p));
        manifests.push_back(Manifest::parse(stores.back()->read(MANIFEST_NAME), p));
        if (manifests.back().genomes.empty()) throw runtime_error(p + " has no genomes");
    }
    const set<string> exclude(opts.exclude.begin(), opts.exclude.end());
    const int threads = max(1, opts.threads);
    vector<string> log;
    auto nameOr = [](const string &s) { return s.empty() ? string("none") : s; };

    /* the tree: every genome but the excluded, under the parent it has wherever it is */
    map<string, UnionGenome> genomes;
    const string root = manifests[0].genomes[0].name;
    if (exclude.count(root)) throw runtime_error("cannot leave out the root, " + root);
    set<string> left;
    for (size_t i = 0; i < manifests.size(); i++) {
        const Manifest &m = manifests[i];
        if (m.genomes[0].name != root)
            throw runtime_error("the roots differ: " + root + " in " + inputs[0] + ", " + m.genomes[0].name + " in " + inputs[i]);
        set<string> parents;
        for (const GenomeEntry &e : m.genomes) parents.insert(e.parent);
        for (const GenomeEntry &e : m.genomes) {   /* a preorder: every genome after its parent */
            if (exclude.count(e.name)) {
                if (parents.count(e.name)) throw runtime_error("cannot leave out " + e.name + ": it has children in " + inputs[i]);
                left.insert(e.name);
                continue;
            }
            if (!e.members.empty())
                throw runtime_error("genome " + e.name + " of " + inputs[i] + " has a " + e.members[0].role +
                                    " member, which a union does not carry");
            auto it = genomes.find(e.name);
            if (it == genomes.end()) {
                UnionGenome g;
                g.name = e.name;
                g.parent = e.parent;
                g.branchLength = e.branchLength;
                g.dna = !e.dnaPath.empty();
                if (!e.parent.empty()) genomes.at(e.parent).children.push_back(e.name);
                it = genomes.emplace(e.name, g).first;
            } else if (it->second.parent != e.parent) {
                throw runtime_error("genome " + e.name + "'s parent is " + nameOr(it->second.parent) + " in " +
                                    inputs[it->second.parts[0].input] + ", " + nameOr(e.parent) + " in " + inputs[i]);
            } else if (it->second.dna != !e.dnaPath.empty()) {
                throw runtime_error("genome " + e.name + " has DNA in some inputs and not in others");
            }
            it->second.parts.push_back(UnionPart{i, &e, SeqTable(), 0});
        }
    }
    for (const string &x : exclude)
        if (!left.count(x)) throw runtime_error("there is no genome " + x + " to leave out");

    /* each genome's sequences: each input's in turn, a genome with children's renamed NAME_i */
    vector<UnionGenome *> all;
    for (auto &kv : genomes) all.push_back(&kv.second);
    parallelEach(all.size(), threads, [&](size_t k, int) {
        UnionGenome &g = *all[k];
        const bool internal = !g.children.empty();
        map<string, size_t> from;   /* a sequence's name in the result -> the input it is from */
        for (UnionPart &p : g.parts) {
            LmapGuard f;
            f.f = openHgn(*stores[p.input], p.e->hgnPath);
            p.seqs = table(f.f, 0);
            p.offset = (uint32_t)g.seqs.size();
            for (auto s : p.seqs) {
                if (internal) s.first += "_" + to_string(p.input);
                auto d = from.emplace(s.first, p.input);
                if (!d.second)
                    throw runtime_error("genome " + g.name + " has a sequence " + s.first + " in both " + inputs[d.first->second] +
                                        " and " + inputs[p.input]);
                g.seqs.push_back(s);
            }
            if (g.seqs.size() > UINT32_MAX) throw runtime_error("genome " + g.name + " would have too many sequences");
        }
    });

    /* the manifest: the tree in preorder, children in order of first appearance */
    Manifest m;
    vector<const UnionGenome *> order;
    function<string(const UnionGenome &)> walk = [&](const UnionGenome &g) -> string {
        order.push_back(&g);
        string s;
        if (!g.children.empty()) {
            s = "(";
            for (size_t k = 0; k < g.children.size(); k++) s += (k ? "," : "") + walk(genomes.at(g.children[k]));
            s += ")";
        }
        s += quoteNewick(g.name);
        if (!g.parent.empty() && g.branchLength >= 0) s += ":" + fmtLength(g.branchLength);
        return s;
    };
    m.newick = walk(genomes.at(root)) + ";";
    set<string> keys;
    for (const Manifest &x : manifests)
        for (auto &kv : x.meta) keys.insert(kv.first);
    for (const string &k : keys) {
        auto first = manifests[0].meta.find(k);
        bool same = first != manifests[0].meta.end();
        for (size_t i = 1; same && i < manifests.size(); i++) {
            auto f = manifests[i].meta.find(k);
            same = f != manifests[i].meta.end() && f->second == first->second;
        }
        if (same) m.meta[k] = first->second;
        else if (!opts.meta.count(k)) log.push_back("alignment metadata " + k + " differs between the inputs: left out");
    }
    for (auto &kv : opts.meta) m.meta[kv.first] = kv.second;
    uint64_t sequences = 0;
    for (const UnionGenome *g : order) {
        GenomeEntry e;
        e.name = g->name;
        e.parent = g->parent;
        e.branchLength = g->parent.empty() ? -1 : g->branchLength;
        e.numSequences = g->seqs.size();
        for (auto &s : g->seqs) e.length += (uint64_t)s.second;
        const string stem = "genomes/" + genomeFileStem(g->name);
        e.hgnPath = stem + ".hgn";
        if (g->dna) e.dnaPath = stem + ".2bit";
        m.genomes.push_back(e);
        sequences += e.numSequences;
    }

    /* the files, genome by genome on threads: into the result's genomes/ for a directory;
     * for a pack, into a scratch directory beside it, then into the pack in order */
    string dir, scratch;   /* scratch: set once this call has made it */
    bool madeOut = false;  /* a directory result: this call made out */
    unique_ptr<PackWriter> w;
    try {
        if (opts.directory) {
            if (mkdir(out.c_str(), 0777) != 0) throw runtime_error("cannot create " + out + ": " + strerror(errno));
            madeOut = true;
            dir = out + "/genomes";
            if (mkdir(dir.c_str(), 0777) != 0) throw runtime_error("cannot create " + dir + ": " + strerror(errno));
        } else {
            const string s = out + ".union-tmp";
            if (mkdir(s.c_str(), 0777) != 0)
                throw runtime_error("cannot create " + s + (errno == EEXIST ? " (left by an interrupted union? remove it)" : ""));
            scratch = dir = s;
            w = PackWriter::create(out);
        }
        auto produce = [&](size_t k, int) -> UnionFiles {
            const UnionGenome &g = *order[k];
            const UnionGenome *parent = g.parent.empty() ? nullptr : &genomes.at(g.parent);
            UnionFiles r;
            const string stem = dir + "/" + genomeFileStem(g.name);
            r.hgnFile = stem + ".hgn";
            /* the runs of every input's branch, its sequences and its parent's offset */
            vector<unique_ptr<lmap_file, void (*)(lmap_file *)>> files;
            vector<HgnPart> parts;
            map<string, string> meta0;
            MetaEdits edits;
            for (const UnionPart &p : g.parts) {
                files.emplace_back(openHgn(*stores[p.input], p.e->hgnPath), lmap_close);
                uint32_t bOffset = 0;
                if (parent) {
                    const UnionPart *pp = parent->part(p.input);
                    if (!pp) throw runtime_error("genome " + g.name + " is in " + inputs[p.input] + " but its parent is not");
                    bOffset = pp->offset;
                }
                parts.push_back(HgnPart{files.back().get(), nullptr, p.offset, bOffset});
                /* the genome's metadata: keys that differ between inputs are left out */
                map<string, string> mm = genomeMeta(files.back().get());
                if (parts.size() == 1) {
                    meta0 = mm;
                    continue;
                }
                for (auto &kv : meta0)
                    if (!mm.count(kv.first) || mm[kv.first] != kv.second) edits[kv.first] = {false, ""};
                for (auto &kv : mm)
                    if (!meta0.count(kv.first)) edits[kv.first] = {false, ""};
            }
            for (auto &kv : edits) r.log.push_back("genome " + g.name + ": metadata " + kv.first + " differs between the inputs: left out");
            writeHgn(parts[0].file, g.name, g.parent, r.hgnFile, g.seqs, parent ? parent->seqs : SeqTable(), parts, &edits);
            if (g.dna) {
                r.dnaFile = stem + ".2bit";
                vector<unique_ptr<tb_file, void (*)(tb_file *)>> dnas;
                vector<tb_file *> ins;
                for (const UnionPart &p : g.parts) {
                    lmap_io *io = stores[p.input]->openMember(p.e->dnaPath);
                    tb_file *t = tb_open_io(io, 1);
                    if (!t) {
                        lmap_io_close(io);
                        throw runtime_error("cannot read " + p.e->dnaPath + " of " + inputs[p.input]);
                    }
                    dnas.emplace_back(t, tb_close);
                    ins.push_back(t);
                    bool same = tb_n_seqs(t) == p.seqs.size();
                    for (uint32_t j = 0; same && j < p.seqs.size(); j++)
                        same = p.seqs[j].first == tb_name(t, j) && tb_length(t, j) == p.seqs[j].second;
                    if (!same) throw runtime_error("genome " + g.name + " of " + inputs[p.input] + ": its DNA does not match its sequences");
                }
                vector<string> names;
                for (auto &s : g.seqs) names.push_back(s.first);
                writeDna(ins, names, r.dnaFile, 0, "the DNA of " + g.name);
            }
            if (!w) {
                r.hgnCrc = fileCrc32(r.hgnFile, &r.hgnBytes);
                if (g.dna) r.dnaCrc = fileCrc32(r.dnaFile, &r.dnaBytes);
            }
            return r;
        };
        auto consume = [&](size_t k, UnionFiles &r) {
            GenomeEntry &e = m.genomes[k];
            if (w) {
                auto put = [&](const string &member, const string &file, uint64_t *bytes) {
                    struct stat fs;
                    if (stat(file.c_str(), &fs) != 0) throw runtime_error("cannot read " + file);
                    *bytes = (uint64_t)fs.st_size;
                    uint32_t c = w->putFile(member, file);
                    unlink(file.c_str());
                    return c;
                };
                e.hgnCrc = put(e.hgnPath, r.hgnFile, &e.hgnBytes);
                if (!e.dnaPath.empty()) e.dnaCrc = put(e.dnaPath, r.dnaFile, &e.dnaBytes);
            } else {
                e.hgnBytes = r.hgnBytes;
                e.hgnCrc = r.hgnCrc;
                e.dnaBytes = r.dnaBytes;
                e.dnaCrc = r.dnaCrc;
            }
            log.insert(log.end(), r.log.begin(), r.log.end());
        };
        orderedParallel<UnionFiles>(m.genomes.size(), threads, produce, consume);
        if (w) {
            w->putBytes(MANIFEST_NAME, m.text());
            w->commit();
            rmdir(scratch.c_str());
        } else {
            m.write(out + "/" + MANIFEST_NAME);
        }
        api::ValidateOptions vo;
        vo.checksums = false;
        vo.deep = false;
        vector<string> problems = api::validate(out, vo);
        if (!problems.empty()) {
            string s;
            for (size_t i = 0; i < problems.size() && i < 5; i++) s += "; " + problems[i];
            throw runtime_error("the union has " + to_string(problems.size()) + " problems" + s);
        }
    } catch (...) {
        const bool packMade = w != nullptr;   /* out did not exist before this call made the pack */
        w.reset();
        if (madeOut) {
            unlink((out + "/" + MANIFEST_NAME).c_str());
            removeFlatDir(out + "/genomes");
            rmdir(out.c_str());
        }
        if (!scratch.empty()) removeFlatDir(scratch);
        if (packMade) {
            unlink(out.c_str());
            unlink((out + ".partial").c_str());
        }
        throw;
    }
    log.push_back("joined " + to_string(inputs.size()) + " alignments: " + to_string(m.genomes.size()) + " genomes, " +
                  to_string(sequences) + " sequences" +
                  (left.empty() ? string() : ", leaving out " + to_string(left.size()) + " genome" + (left.size() > 1 ? "s" : "")));
    return log;
}
}
