/*
 * hal mutations: what changed on each branch, from that branch alone.
 *
 * The branch above genome C (its parent P) is C's runs: maximal gapless colinear
 * stretches pairing C's bases with P's.  A C base has at most one P base; a P base has
 * any number of C bases (its copies).  Everything here is a function of those runs and
 * the two genomes' DNA -- not of siblings, nor of how anything else is cut -- and exact:
 * no thresholds, no merging of nearby gaps (notes: mutations-design.md).
 *
 * Bases, each counted once:
 *   C's bases are aligned (they have a P base) or inserted;
 *   P's bases are deleted (no copy in C), single copy, or duplicated (k >= 2 copies, k - 1
 *   of them gained), so aligned = P's bases - deleted + gained;
 *   each aligned pair, P's base against C's on P's strand: a match, a transition, a
 *   transversion, or a pair with an N.
 *
 * Junctions: walking each C sequence along its runs, the gap between two consecutive runs
 * is one junction, named by where the second run picks up on P against where the first
 * left it:
 *   insertion       the same place: the C bases between are inserted
 *   deletion        further on, on the same strand, past P bases with no copy in C
 *   replacement     both
 *   forwardJump     further on, but past P bases that have a copy elsewhere
 *   backwardJump    back on the same strand (a tandem duplication's junction, among others)
 *   strandChange    the other strand of the same P sequence (an inversion's junction)
 *   sequenceChange  another P sequence, not from the end of one to the start of the other
 *   contigJoin      from the end of one P sequence to the start of another, past only P
 *                   bases with no copy: P's order of its sequences is unknown, so this is
 *                   not an event
 * Each end of a C sequence is a childEnd where its P sequence ends too (past only P bases
 * with no copy), or a childEndInside (a fission, or an assembly break), and a C sequence
 * with no run is an unalignedSequence.  Every inserted base is in exactly one of these.
 *
 * Work is cut into pieces of each genome (C's for the junctions and pairs, P's for the
 * copy numbers), done on threads and taken in order: the output is the same for any
 * --threads.
 */
#include "hal3Alignment.h"
#include "hal3Cli.h"
#include "hal3Liftover.h"
#include "hal3TextOut.h"
#include "hal3Walk.h"

#include <algorithm>
#include <array>
#include <getopt.h>
#include <iostream>
#include <map>
#include <memory>
#include <queue>
#include <set>
#include <sstream>

using namespace std;

namespace hal3 {

static const char *MUTATIONS_USAGE =
    "usage: hal mutations [options] <alignment>\n"
    "What changed on each branch, from that branch's runs and the two genomes' DNA alone: a\n"
    "table with a row per branch, named by its child genome.  Exact: no thresholds.\n"
    "\n"
    "Bases (each counted once):\n"
    "  childBases, parentBases   the two genomes' lengths\n"
    "  alignedBases              child bases with a parent base\n"
    "  insertedBases             child bases with none\n"
    "  deletedBases              parent bases with no child copy\n"
    "  duplicatedBases           parent bases with 2 or more copies\n"
    "  gainedCopies              their copies past the first: alignedBases = parentBases -\n"
    "                            deletedBases + gainedCopies\n"
    "  matches, transitions, transversions, nPairs\n"
    "                            aligned pairs, parent base against child base on the parent's\n"
    "                            strand (nPairs: an N in either); NA without DNA\n"
    "Junctions: walking each child sequence along its runs, each gap between two runs, by\n"
    "where the second picks up on the parent against where the first left it:\n"
    "  insertions, insertionBases        the same place, child bases between\n"
    "  deletions, deletionBases          further on, past parent bases with no copy\n"
    "  replacements, replacementInserted, replacementDeleted   both at once\n"
    "  forwardJumps                      further on, past parent bases with a copy elsewhere\n"
    "  backwardJumps                     back on the same strand\n"
    "  strandChanges                     the other strand of the same parent sequence\n"
    "  sequenceChanges                   another parent sequence (not a contig join)\n"
    "  contigJoins                       from one parent sequence's end to another's start,\n"
    "                                    past only bases with no copy: not an event\n"
    "  childEndsInside                   child sequence ends inside a parent sequence\n"
    "  unalignedSequences                child sequences with no aligned base\n"
    "  deletedSequences                  parent sequences with no copy at all\n"
    "options:\n"
    "  --genomes a,b      only the branches above these genomes (default: every branch)\n"
    "  --events F         every junction and child sequence end (childEnd, childEndInside,\n"
    "                     unalignedSequence), as BED in child coordinates: chrom start end type\n"
    "                     genome, then where the child leaves the parent before it\n"
    "                     (fromSeq fromPos fromStrand) and where it returns after (toSeq toPos\n"
    "                     toStrand; '.' at sequence ends), then inserted and deleted bases\n"
    "                     (deleted: parent bases with no copy that it passes)\n"
    "  --parentEvents F   parent stretches with no copy (deleted, deletedAtEnd,\n"
    "                     deletedSequence) or 2 or more (duplicated), as BED in parent\n"
    "                     coordinates: chrom start end type genome copies\n"
    "  --spectra F        indel lengths, exact: genome type inserted deleted count\n"
    "  --substitutions F  aligned pairs: genome parentBase childBase count (A C G T N)\n"
    "                     (an output name ending .gz is BGZF)\n"
    "  --threads N        on N threads (default 1); the output is the same for any N\n"
    "  -h, --help\n";

namespace {

enum Junction {
    INSERTION, DELETION, REPLACEMENT, FORWARD_JUMP, BACKWARD_JUMP, STRAND_CHANGE, SEQUENCE_CHANGE, CONTIG_JOIN, CHILD_END,
    CHILD_END_INSIDE, UNALIGNED_SEQUENCE, NUM_JUNCTIONS
};
const char *const JUNCTION_NAMES[NUM_JUNCTIONS] = {
    "insertion",      "deletion",   "replacement", "forwardJump",    "backwardJump",     "strandChange",
    "sequenceChange", "contigJoin", "childEnd",    "childEndInside", "unalignedSequence"};

const char BASE_NAMES[] = "ACGTN";

struct BaseCodes {
    uint8_t code[256];
    BaseCodes() {
        for (int c = 0; c < 256; c++) code[c] = 4;
        code['A'] = code['a'] = 0;
        code['C'] = code['c'] = 1;
        code['G'] = code['g'] = 2;
        code['T'] = code['t'] = 3;
    }
};
const BaseCodes BASES;

/* A pair is a transition when both bases are purines (A, G) or both pyrimidines. */
inline bool purine(int b) { return b == 0 || b == 2; }

typedef array<int64_t, 3> SpectrumKey;   /* type, inserted, deleted */

struct Tally {
    uint64_t aligned = 0;
    uint64_t pairs[5][5] = {};
    uint64_t events[NUM_JUNCTIONS] = {}, inserted[NUM_JUNCTIONS] = {}, deleted[NUM_JUNCTIONS] = {};
    uint64_t deletedBases = 0, duplicatedBases = 0, gainedCopies = 0;
    map<SpectrumKey, uint64_t> spectrum;

    void add(const Tally &o) {
        aligned += o.aligned;
        for (int i = 0; i < 5; i++)
            for (int j = 0; j < 5; j++) pairs[i][j] += o.pairs[i][j];
        for (int k = 0; k < NUM_JUNCTIONS; k++) {
            events[k] += o.events[k];
            inserted[k] += o.inserted[k];
            deleted[k] += o.deleted[k];
        }
        deletedBases += o.deletedBases;
        duplicatedBases += o.duplicatedBases;
        gainedCopies += o.gainedCopies;
        for (auto &e : o.spectrum) spectrum[e.first] += e.second;
    }
};

/* A stretch of the parent with one copy number other than 1. */
struct Stretch {
    uint32_t seq;
    int64_t start, end;
    uint32_t copies;
};

/* A piece of work: genome coordinates [lo, hi) of a branch's child, or of its parent. */
struct Item {
    size_t branch;
    bool parentSide;
    int64_t lo, hi;
    bool last;   /* the branch's last piece */
};

struct ItemOut {
    Tally tally;
    string events;              /* junction lines */
    vector<Stretch> stretches;  /* in parent order */
};

/* For each sequence of g overlapping genome coordinates [lo, hi): f(seq, its part of it). */
void forSequences(const Genome *g, int64_t lo, int64_t hi, const function<void(uint32_t, int64_t, int64_t)> &f) {
    uint32_t n = g->numSequences(), a = 0, b = n;
    while (a < b) {
        uint32_t m = a + (b - a) / 2;
        if (g->sequenceStart(m) + g->sequenceLength(m) <= lo) a = m + 1;
        else b = m;
    }
    for (uint32_t s = a; s < n && g->sequenceStart(s) < hi; s++) {
        int64_t st = g->sequenceStart(s), len = g->sequenceLength(s);
        int64_t x = max(lo, st) - st, y = min(hi, st + len) - st;
        if (x < y) f(s, x, y);
    }
}

typedef unique_ptr<lmap_cursor, void (*)(lmap_cursor *)> CursorPtr;

CursorPtr openCursor(const Genome *child, int axis, uint32_t member) {
    CursorPtr c(lmap_cursor_open(child->hgn(), axis, member, nullptr, 0, 0), lmap_cursor_close);
    if (!c) throw runtime_error("cannot read " + child->name() + "'s genome file");
    return c;
}

/* Where a run meets the parent: a side of a junction. */
struct Side {
    uint32_t seq;
    int64_t pos;
    bool reversed;
};

/* The junctions and aligned pairs of one piece of a child genome. */
class ChildWalk {
  public:
    ChildWalk(const Genome *child, bool dna, DnaReader &dnaReader, CursorCache &cursors, bool lines, ItemOut &out)
        : _child(child), _parent(child->parent()), _f(child->hgn()), _dna(dna), _dnaReader(dnaReader), _cursors(cursors),
          _lines(lines), _out(out) {}

    /* the junctions after each run starting in [lo, hi) of child sequence seq (and the
     * sequence's start, if its first run is one of them), and those runs' pairs */
    void window(uint32_t seq, int64_t lo, int64_t hi) {
        _seq = seq;
        const int64_t len = _child->sequenceLength(seq);
        const lmap_member *m = lmap_member_at(_f, 0, seq);
        if (!(m->axis_max > m->axis_min)) {   /* no run */
            if (lo == 0) junction(UNALIGNED_SEQUENCE, 0, len, nullptr, nullptr, 0);
            return;
        }
        CursorPtr c = openCursor(_child, 0, seq);
        lmap_hit h, prev = lmap_hit();
        bool have = false, ended = true;
        int rc = lmap_cursor_seek(c.get(), lo, len);
        while (rc == 0 && (rc = lmap_cursor_next(c.get(), &h)) == 1) {
            rc = 0;
            if (h.a < lo) continue;   /* the previous piece's */
            if (h.a >= hi) {          /* the next piece's: only the junction to it is ours */
                if (have) between(prev, h);
                ended = false;
                break;
            }
            pairs(h);
            if (have) between(prev, h);
            else if (h.a == (int64_t)m->axis_min) sequenceStart(h);
            prev = h;
            have = true;
        }
        if (rc < 0) throw runtime_error("cannot read " + _child->name() + "'s genome file");
        if (have && ended) sequenceEnd(prev, len);
    }

  private:
    static const int64_t PIECE = 1 << 20;
    const Genome *_child, *_parent;
    lmap_file *_f;
    bool _dna;
    DnaReader &_dnaReader;
    CursorCache &_cursors;
    bool _lines;
    ItemOut &_out;
    uint32_t _seq = 0;
    string _pbuf, _cbuf;

    /* where h leaves the parent (its last base's far side, in its direction) and where
     * it enters it */
    static Side exitOf(const lmap_hit &h) { return Side{h.b_member, h.strand ? h.b : h.b + h.len, h.strand != 0}; }
    static Side entryOf(const lmap_hit &h) { return Side{h.b_member, h.strand ? h.b + h.len : h.b, h.strand != 0}; }

    /* parent bases from s onwards (in its direction) to its sequence's end: how many, and
     * whether none of them has a copy */
    int64_t pastEnd(const Side &s, bool &clear) const {
        const lmap_member *pm = lmap_member_at(_f, 1, s.seq);
        clear = s.reversed ? (int64_t)pm->axis_min == s.pos : (int64_t)pm->axis_max == s.pos;
        return s.reversed ? s.pos : _parent->sequenceLength(s.seq) - s.pos;
    }
    /* parent bases before s (against its direction) back to its sequence's start */
    int64_t beforeStart(const Side &s, bool &clear) const {
        const lmap_member *pm = lmap_member_at(_f, 1, s.seq);
        clear = s.reversed ? (int64_t)pm->axis_max == s.pos : (int64_t)pm->axis_min == s.pos;
        return s.reversed ? _parent->sequenceLength(s.seq) - s.pos : s.pos;
    }

    void pairs(const lmap_hit &h) {
        Tally &t = _out.tally;
        t.aligned += (uint64_t)h.len;
        if (!_dna) return;
        for (int64_t off = 0; off < h.len; off += PIECE) {
            const int64_t n = min(PIECE, h.len - off);
            /* child [a+off, +n) pairs with parent [pStart, +n), reversed when h is */
            const int64_t pStart = h.strand ? h.b + h.len - off - n : h.b + off;
            _dnaReader.fetch(_parent, h.b_member, pStart, pStart + n, _pbuf, true);
            _dnaReader.fetch(_child, h.a_member, h.a + off, h.a + off + n, _cbuf, true);
            if (h.strand) reverseComplement(_cbuf);
            for (int64_t k = 0; k < n; k++)
                t.pairs[BASES.code[(uint8_t)_pbuf[(size_t)k]]][BASES.code[(uint8_t)_cbuf[(size_t)k]]]++;
        }
    }

    void between(const lmap_hit &r1, const lmap_hit &r2) {
        const int64_t start = r1.a + r1.len, end = r2.a;
        const Side from = exitOf(r1), to = entryOf(r2);
        Junction type;
        int64_t deleted = 0;
        if (from.seq == to.seq && from.reversed == to.reversed) {
            const int64_t d = from.reversed ? from.pos - to.pos : to.pos - from.pos;
            if (d < 0) {
                type = BACKWARD_JUMP;
            } else if (d == 0 && end == start) {
                return;   /* one run, stored in pieces */
            } else {
                const int64_t lo = from.reversed ? to.pos : from.pos, hi = lo + d;
                if (d > 0 && _cursors.any(_child, 1, from.seq, lo, hi)) {
                    type = FORWARD_JUMP;
                } else {
                    type = d == 0 ? INSERTION : end == start ? DELETION : REPLACEMENT;
                    deleted = d;
                }
            }
        } else if (from.seq == to.seq) {
            type = STRAND_CHANGE;
        } else {
            bool tailClear, headClear;
            const int64_t tail = pastEnd(from, tailClear), head = beforeStart(to, headClear);
            if (tailClear && headClear) {
                type = CONTIG_JOIN;
                deleted = tail + head;
            } else {
                type = SEQUENCE_CHANGE;
            }
        }
        junction(type, start, end, &from, &to, deleted);
    }

    void sequenceStart(const lmap_hit &h) {
        const Side to = entryOf(h);
        bool clear;
        const int64_t head = beforeStart(to, clear);
        junction(clear ? CHILD_END : CHILD_END_INSIDE, 0, h.a, nullptr, &to, clear ? head : 0);
    }

    void sequenceEnd(const lmap_hit &h, int64_t len) {
        const Side from = exitOf(h);
        bool clear;
        const int64_t tail = pastEnd(from, clear);
        junction(clear ? CHILD_END : CHILD_END_INSIDE, h.a + h.len, len, &from, nullptr, clear ? tail : 0);
    }

    void junction(Junction type, int64_t start, int64_t end, const Side *from, const Side *to, int64_t deleted) {
        Tally &t = _out.tally;
        const int64_t inserted = end - start;
        t.events[type]++;
        t.inserted[type] += (uint64_t)inserted;
        t.deleted[type] += (uint64_t)deleted;
        if (type == INSERTION || type == DELETION || type == REPLACEMENT) t.spectrum[SpectrumKey{type, inserted, deleted}]++;
        if (!_lines) return;
        string &s = _out.events;
        char buf[64];
        s += _child->sequenceName(_seq);
        snprintf(buf, sizeof buf, "\t%lld\t%lld\t", (long long)start, (long long)end);
        s += buf;
        s += JUNCTION_NAMES[type];
        s += '\t';
        s += _child->name();
        for (const Side *side : {from, to}) {
            if (!side) {
                s += "\t.\t.\t.";
                continue;
            }
            s += '\t';
            s += _parent->sequenceName(side->seq);
            snprintf(buf, sizeof buf, "\t%lld\t%c", (long long)side->pos, side->reversed ? '-' : '+');
            s += buf;
        }
        snprintf(buf, sizeof buf, "\t%lld\t%lld\n", (long long)inserted, (long long)deleted);
        s += buf;
    }
};

/* The copy number of each base of [lo, hi) of parent sequence seq, from the runs of
 * child's branch: the bases counted, and the stretches with other than one copy. */
void parentWindow(const Genome *child, uint32_t seq, int64_t lo, int64_t hi, ItemOut &out) {
    Tally &t = out.tally;
    auto stretch = [&](int64_t a, int64_t b, size_t k) {
        if (k == 1) return;
        if (k == 0) {
            t.deletedBases += (uint64_t)(b - a);
        } else {
            t.duplicatedBases += (uint64_t)(b - a);
            t.gainedCopies += (uint64_t)(b - a) * (k - 1);
        }
        if (!out.stretches.empty()) {
            Stretch &p = out.stretches.back();
            if (p.seq == seq && p.end == a && p.copies == k) {
                p.end = b;
                return;
            }
        }
        out.stretches.push_back(Stretch{seq, a, b, (uint32_t)k});
    };
    priority_queue<int64_t, vector<int64_t>, greater<int64_t>> ends;   /* of the runs covering pos */
    int64_t pos = lo;
    auto advanceTo = [&](int64_t x) {
        while (!ends.empty() && ends.top() <= x) {
            const int64_t e = ends.top();
            if (e > pos) {
                stretch(pos, e, ends.size());
                pos = e;
            }
            ends.pop();
        }
        if (x > pos) {
            stretch(pos, x, ends.size());
            pos = x;
        }
    };
    CursorPtr c = openCursor(child, 1, seq);
    lmap_hit h;
    int rc = lmap_cursor_seek(c.get(), lo, hi);
    while (rc == 0 && (rc = lmap_cursor_next(c.get(), &h)) == 1) {
        rc = 0;
        const int64_t s = max(h.b, lo), e = min(h.b + h.len, hi);
        if (s >= e) continue;
        advanceTo(s);
        ends.push(e);
    }
    if (rc < 0) throw runtime_error("cannot read " + child->name() + "'s genome file");
    advanceTo(hi);
}

/* An output file, plain or BGZF (by --bgzip or a .gz name); nothing for "". */
struct Output {
    unique_ptr<FileSink> sink;
    unique_ptr<TextOut> text;
    bool bgzf = false;
    explicit Output(const string &path) {
        if (path.empty()) return;
        bgzf = path.size() > 3 && path.compare(path.size() - 3, 3, ".gz") == 0;
        sink.reset(new FileSink(path));
        text.reset(new TextOut(*sink, bgzf));
    }
    explicit operator bool() const { return (bool)text; }
    void put(const string &s) { text->put(s); }
    void close() {
        if (!text) return;
        text->finish();
        if (bgzf) writeBgzfEof(*sink);
        sink->close();
    }
};

string fmtCount(uint64_t v) { return to_string(v); }
}

int main_mutations(int argc, char **argv) {
    return runCommand("mutations", [&]() {
        string genomesOpt, eventsPath, parentEventsPath, spectraPath, substitutionsPath;
        int64_t threads = 1, chunk = 10 << 20;
        enum { GENOMES = 1000, EVENTS, PARENT_EVENTS, SPECTRA, SUBSTITUTIONS, THREADS, CHUNK };
        static const option longOpts[] = {{"genomes", required_argument, nullptr, GENOMES},
                                          {"events", required_argument, nullptr, EVENTS},
                                          {"parentEvents", required_argument, nullptr, PARENT_EVENTS},
                                          {"spectra", required_argument, nullptr, SPECTRA},
                                          {"substitutions", required_argument, nullptr, SUBSTITUTIONS},
                                          {"threads", required_argument, nullptr, THREADS},
                                          {"chunk", required_argument, nullptr, CHUNK},
                                          {"help", no_argument, nullptr, 'h'},
                                          {nullptr, 0, nullptr, 0}};
        int c;
        while ((c = getopt_long(argc, argv, "h", longOpts, nullptr)) != -1) {
            switch (c) {
            case GENOMES: genomesOpt = optarg; break;
            case EVENTS: eventsPath = optarg; break;
            case PARENT_EVENTS: parentEventsPath = optarg; break;
            case SPECTRA: spectraPath = optarg; break;
            case SUBSTITUTIONS: substitutionsPath = optarg; break;
            case THREADS: threads = parseInt("threads", optarg); break;
            case CHUNK: chunk = parseInt("chunk", optarg); break;
            case 'h': cout << MUTATIONS_USAGE; return 0;
            default: throw CliError("bad option");
            }
        }
        if (argc - optind != 1) throw CliError("expected 1 argument, got " + to_string(argc - optind));
        if (threads < 1 || chunk < 1) throw CliError("--threads and --chunk must be positive");

        Alignment aln(argv[optind]);
        /* the branches, in the alignment's order (a preorder) */
        vector<const Genome *> branches;
        if (genomesOpt.empty()) {
            for (const GenomeEntry &e : aln.manifest().genomes)
                if (!e.parent.empty()) branches.push_back(aln.genome(e.name));
        } else {
            set<const Genome *> want;
            stringstream ss(genomesOpt);
            string t;
            while (getline(ss, t, ',')) {
                if (t.empty()) continue;
                const Genome *g = aln.genome(t);
                if (!g) throw runtime_error("no genome " + t);
                if (!g->parent()) throw runtime_error(t + " is the root: it has no branch above it");
                want.insert(g);
            }
            for (const GenomeEntry &e : aln.manifest().genomes)
                if (want.count(aln.genome(e.name))) branches.push_back(aln.genome(e.name));
        }
        vector<bool> dna(branches.size());
        for (size_t b = 0; b < branches.size(); b++) {
            const GenomeEntry *ce = aln.manifest().find(branches[b]->name());
            const GenomeEntry *pe = aln.manifest().find(branches[b]->parent()->name());
            dna[b] = !ce->dnaPath.empty() && !pe->dnaPath.empty();
        }

        vector<Item> items;
        auto lengthOf = [&](const Genome *g) { return (int64_t)aln.manifest().find(g->name())->length; };
        for (size_t b = 0; b < branches.size(); b++) {
            const size_t first = items.size();
            for (int side = 0; side < 2; side++) {
                const Genome *g = side ? branches[b]->parent() : branches[b];
                const int64_t total = lengthOf(g);
                for (int64_t x = 0; x < total; x += chunk) items.push_back(Item{b, side == 1, x, min(total, x + chunk), false});
            }
            if (items.size() == first) items.push_back(Item{b, false, 0, 0, false});
            items.back().last = true;
        }

        Output events(eventsPath), parentEvents(parentEventsPath), spectra(spectraPath), substitutions(substitutionsPath);
        if (events)
            events.put("#chrom\tstart\tend\ttype\tgenome\tfromSeq\tfromPos\tfromStrand\ttoSeq\ttoPos\ttoStrand\tinserted\tdeleted\n");
        if (parentEvents) parentEvents.put("#chrom\tstart\tend\ttype\tgenome\tcopies\n");
        if (spectra) spectra.put("genome\ttype\tinserted\tdeleted\tcount\n");
        if (substitutions) substitutions.put("genome\tparentBase\tchildBase\tcount\n");
        cout << "genome\tparent\tbranchLength\tchildBases\tparentBases\talignedBases\tinsertedBases\tdeletedBases\t"
                "duplicatedBases\tgainedCopies\tmatches\ttransitions\ttransversions\tnPairs\tinsertions\tinsertionBases\t"
                "deletions\tdeletionBases\treplacements\treplacementInserted\treplacementDeleted\tforwardJumps\t"
                "backwardJumps\tstrandChanges\tsequenceChanges\tcontigJoins\tchildEndsInside\tunalignedSequences\t"
                "deletedSequences\n";

        vector<unique_ptr<DnaReader>> dnaReaders;
        vector<unique_ptr<CursorCache>> cursors;
        for (int64_t w = 0; w < threads; w++) {
            dnaReaders.emplace_back(new DnaReader(aln));
            cursors.emplace_back(new CursorCache());
        }

        /* the consumer's state for the branch in hand */
        Tally sum;
        uint64_t deletedSequences = 0;
        Stretch pending{0, 0, 0, 0};
        bool havePending = false;
        const Genome *parent = nullptr, *child = nullptr;
        auto flush = [&]() {
            if (!havePending) return;
            havePending = false;
            const int64_t plen = parent->sequenceLength(pending.seq);
            const char *type = "duplicated";
            if (pending.copies == 0) {
                if (pending.start == 0 && pending.end == plen) {
                    type = "deletedSequence";
                    deletedSequences++;
                } else {
                    type = pending.start == 0 || pending.end == plen ? "deletedAtEnd" : "deleted";
                }
            }
            if (!parentEvents) return;
            char buf[96];
            snprintf(buf, sizeof buf, "\t%lld\t%lld\t%s\t", (long long)pending.start, (long long)pending.end, type);
            parentEvents.put(parent->sequenceName(pending.seq) + string(buf) + child->name() + "\t" +
                             to_string(pending.copies) + "\n");
        };

        orderedParallel<ItemOut>(
            items.size(), (int)threads,
            [&](size_t k, int w) {
                const Item &it = items[k];
                const Genome *g = branches[it.branch];
                ItemOut out;
                if (it.parentSide) {
                    forSequences(g->parent(), it.lo, it.hi,
                                 [&](uint32_t s, int64_t lo, int64_t hi) { parentWindow(g, s, lo, hi, out); });
                } else {
                    ChildWalk walk(g, dna[it.branch], *dnaReaders[(size_t)w], *cursors[(size_t)w], (bool)events, out);
                    forSequences(g, it.lo, it.hi, [&](uint32_t s, int64_t lo, int64_t hi) { walk.window(s, lo, hi); });
                    dnaReaders[(size_t)w]->recycle();
                }
                return out;
            },
            [&](size_t k, ItemOut &out) {
                const Item &it = items[k];
                child = branches[it.branch];
                parent = child->parent();
                sum.add(out.tally);
                if (events) events.put(out.events);
                for (const Stretch &s : out.stretches) {
                    if (havePending && pending.seq == s.seq && pending.end == s.start && pending.copies == s.copies) {
                        pending.end = s.end;
                        continue;
                    }
                    flush();
                    pending = s;
                    havePending = true;
                }
                if (!it.last) return;
                flush();

                const int64_t childBases = lengthOf(child), parentBases = lengthOf(parent);
                uint64_t insertedSum = 0;
                for (int j = 0; j < NUM_JUNCTIONS; j++) insertedSum += sum.inserted[j];
                if (insertedSum != (uint64_t)childBases - sum.aligned ||
                    sum.aligned != (uint64_t)parentBases - sum.deletedBases + sum.gainedCopies)
                    throw runtime_error("the counts of the branch above " + child->name() +
                                        " do not add up: its genome file is inconsistent (try hal validate)");
                uint64_t matches = 0, transitions = 0, transversions = 0, nPairs = 0;
                for (int i = 0; i < 5; i++)
                    for (int j = 0; j < 5; j++) {
                        const uint64_t v = sum.pairs[i][j];
                        if (i == 4 || j == 4) nPairs += v;
                        else if (i == j) matches += v;
                        else if (purine(i) == purine(j)) transitions += v;
                        else transversions += v;
                    }
                const bool haveDna = dna[it.branch];
                char bl[32];
                snprintf(bl, sizeof bl, "%g", aln.manifest().find(child->name())->branchLength);
                const uint64_t *n = sum.events;
                const vector<string> row = {
                    child->name(), parent->name(), bl, fmtCount((uint64_t)childBases), fmtCount((uint64_t)parentBases),
                    fmtCount(sum.aligned), fmtCount((uint64_t)childBases - sum.aligned), fmtCount(sum.deletedBases),
                    fmtCount(sum.duplicatedBases), fmtCount(sum.gainedCopies), haveDna ? fmtCount(matches) : "NA",
                    haveDna ? fmtCount(transitions) : "NA", haveDna ? fmtCount(transversions) : "NA",
                    haveDna ? fmtCount(nPairs) : "NA", fmtCount(n[INSERTION]), fmtCount(sum.inserted[INSERTION]),
                    fmtCount(n[DELETION]), fmtCount(sum.deleted[DELETION]), fmtCount(n[REPLACEMENT]),
                    fmtCount(sum.inserted[REPLACEMENT]), fmtCount(sum.deleted[REPLACEMENT]), fmtCount(n[FORWARD_JUMP]),
                    fmtCount(n[BACKWARD_JUMP]), fmtCount(n[STRAND_CHANGE]), fmtCount(n[SEQUENCE_CHANGE]),
                    fmtCount(n[CONTIG_JOIN]), fmtCount(n[CHILD_END_INSIDE]), fmtCount(n[UNALIGNED_SEQUENCE]),
                    fmtCount(deletedSequences)};
                string line;
                for (size_t j = 0; j < row.size(); j++) line += (j ? "\t" : "") + row[j];
                cout << line << "\n";
                if (spectra)
                    for (auto &e : sum.spectrum)
                        spectra.put(child->name() + "\t" + JUNCTION_NAMES[e.first[0]] + "\t" + to_string(e.first[1]) + "\t" +
                                    to_string(e.first[2]) + "\t" + to_string(e.second) + "\n");
                if (substitutions && haveDna)
                    for (int i = 0; i < 5; i++)
                        for (int j = 0; j < 5; j++)
                            substitutions.put(child->name() + "\t" + BASE_NAMES[i] + "\t" + BASE_NAMES[j] + "\t" +
                                              to_string(sum.pairs[i][j]) + "\n");
                sum = Tally();
                deletedSequences = 0;
            });
        events.close();
        parentEvents.close();
        spectra.close();
        substitutions.close();
        cout.flush();
        if (!cout) throw runtime_error("write failed");
        return 0;
    });
}
}
