/*
 * hal mutations: what changed on each branch, from that branch alone.
 *
 * The branch above genome C (its parent P) is C's runs: maximal gapless colinear
 * stretches pairing C's bases with P's.  A C base has at most one P base; a P base has
 * any number of C bases (its copies).  Everything here is a function of those runs and
 * the two genomes' DNA -- not of siblings (but for --ancestors), nor of how anything else
 * is cut -- and exact: no thresholds, no merging of nearby gaps (notes:
 * mutations-design.md).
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
 * Rearrangements and duplications.  A parent base is single copy when it has one copy
 * and is not skipped by a forward jump inside a duplication (the parent bases on both
 * sides of the stretch the jump skips have two or more copies: that is a deletion in one
 * copy, and the stretch is the duplication's); it is duplicated when it has two or more
 * copies, or is so skipped.  Each run is cut where its parent bases change class, so the
 * child's aligned bases are single-copy pieces and duplicated pieces, in child order.
 *   Blocks: the single-copy pieces chained along the child -- past inserted bases and
 *   duplicated pieces -- while each picks up on the same parent sequence and strand
 *   further on, past no single-copy parent base.  Every single-copy parent base is in
 *   one block; blocks are maximal, and none overlap on the parent.
 *   Rearrangements: the adjacency graph of the blocks -- each block's two ends, joined
 *   by its neighbours along the parent's sequences and along the child's -- falls into
 *   cycles and paths, each one rearrangement, independent of the others.  Its DCJ cost
 *   (double cut and join operations) is ends/2 - 1 for a cycle, and for a path ends/2,
 *   less 1/2 when one of its two ends is a parent sequence's end and the other a child
 *   sequence's.  Named when that is unambiguous: an inversion (a cycle of 4 ends on one
 *   parent and one child sequence), a translocation (4 ends, two of each), a
 *   transposition (6 ends, one of each, every block on the same strand); contigJoin (2
 *   parent sequence ends joined) and childBreak (2 child sequence ends) are not events;
 *   all else is complex.  A rearrangement with duplicated bases in one of its child gaps
 *   is near a duplication: it may be one copy's differential loss, seen as a move.
 *   Duplications: the duplicated pieces between two single-copy pieces, together: tandem
 *   when they hold two copies of some parent base; inPlace when the single-copy pieces
 *   around them chain and they lie between those, colinear; else dispersed.
 *
 * Ancestors (--ancestors), the one place siblings meet: each pair of consecutive blocks
 * along a child sequence joins two points of the parent, each on a side (where the child
 * leaves the parent, and where it returns); a point past which the child has no block of
 * that parent sequence is put at the sequence's end.  A join every child of an ancestor
 * has, the ancestor lacks: between two of its sequence ends it is a missed join (its
 * reconstruction could have joined them), else unsupported (its own adjacency there is in
 * none of its children).  Reported only: no branch's counts change.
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
#include <cstring>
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
    "Rearrangements, of single-copy blocks (each single-copy parent base's one copy, chained\n"
    "along the child past indels and duplicated bases; a forward jump inside a duplication is\n"
    "a deletion in one copy, and what it skips is duplicated): each cycle or path of their\n"
    "adjacency graph is one, independent of the others (see --rearrangements):\n"
    "  singleCopyBlocks                  the blocks\n"
    "  inversions, translocations, transpositions, complexRearrangements\n"
    "  rearrangementDCJ                  their double cut and join operations, in all\n"
    "  rearrangementsNearDuplications    those with duplicated bases in a child gap between\n"
    "                                    their blocks (perhaps a copy's partial loss)\n"
    "Duplications: duplicated bases between two single-copy pieces of the child:\n"
    "  tandemDuplications                holding two copies of a parent base\n"
    "  inPlaceCopies                     between single-copy pieces that chain, colinear\n"
    "  dispersedCopies                   the others\n"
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
    "  --blocks F         the single-copy blocks, as BED in child coordinates: chrom start end\n"
    "                     genome parentSeq parentStart parentEnd strand\n"
    "  --rearrangements F each rearrangement's child adjacencies and child sequence ends, as\n"
    "                     BED in child coordinates: chrom start end type genome component\n"
    "                     shape (cycle, path) ends blocks dcj nearDup, then the parent sides as for\n"
    "                     --events (inversion, translocation, transposition, complex;\n"
    "                     contigJoin and childBreak are not events)\n"
    "  --duplications F   duplicated stretches of the child, as BED in child coordinates:\n"
    "                     chrom start end type genome parentSeq parentStart parentEnd strand\n"
    "                     copies pieces (type tandem, inPlace or dispersed; the parent span\n"
    "                     and strand '.' when its pieces are on several)\n"
    "  --ancestors F      each ancestor with two or more children, when all their branches are\n"
    "                     done (see --genomes): the joins every child has that it lacks.  A\n"
    "                     join: two consecutive blocks along a child sequence, the two parent\n"
    "                     points where it leaves the parent and returns, each on its side (a\n"
    "                     point with no block past it on that parent sequence is put at the\n"
    "                     sequence's end).  genome children sequences childJoins (each\n"
    "                     child's) missedJoins (both points sequence ends: the ancestor could\n"
    "                     have joined those sequences) unsupportedJoins (the others: its own\n"
    "                     adjacency there is in no child).  Branch counts are unchanged\n"
    "  --ancestorJoins F  those joins, as BED in the ancestor's coordinates: chrom start end\n"
    "                     type genome fromSeq fromPos fromStrand toSeq toPos toStrand, as\n"
    "                     --events (type missedJoin or unsupportedJoin)\n"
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

/* An interval of a parent sequence, on a strand. */
struct Interval {
    uint32_t seq;
    int64_t start, end;
    bool reversed;
};

/* Aligned bases of the child, in child order, of one class by their parent bases' copy
 * number: single copy -- a colinear chain, [pStart, pEnd) of parent sequence pseq on one
 * strand -- or duplicated (2 or more copies), with the parent intervals of its pieces. */
struct Coarse {
    uint32_t cseq;
    int64_t cStart, cEnd;
    bool dup;
    uint32_t pseq;
    int64_t pStart, pEnd;
    bool reversed;
    uint32_t maxCopies;
    vector<Interval> pieces;
    bool dupBefore = false, dupAfter = false;   /* a block: duplicated bases next to it in the child */
};

/* The copy number of each base of [lo, hi) of parent sequence seq on child's branch, as
 * stretches in order (neighbours may have the same number): visit(a, b, k) until it
 * returns false. */
void sweepCopies(CursorCache &cursors, const Genome *child, uint32_t seq, int64_t lo, int64_t hi,
                 const function<bool(int64_t, int64_t, size_t)> &visit) {
    priority_queue<int64_t, vector<int64_t>, greater<int64_t>> ends;   /* of the runs covering pos */
    int64_t pos = lo;
    bool go = true;
    auto advanceTo = [&](int64_t x) {
        while (go && !ends.empty() && ends.top() <= x) {
            const int64_t e = ends.top();
            if (e > pos) {
                go = visit(pos, e, ends.size());
                pos = e;
            }
            ends.pop();
        }
        if (go && x > pos) {
            go = visit(pos, x, ends.size());
            pos = x;
        }
    };
    cursors.scan(child, 1, seq, lo, hi, [&](const lmap_hit &h) {
        const int64_t s = max(h.b, lo), e = min(h.b + h.len, hi);
        if (s < e) {
            advanceTo(s);
            ends.push(e);
        }
        return go;
    });
    advanceTo(hi);
}

/* Parent stretches skipped by a forward jump inside a duplication -- the parent bases on
 * both sides of the stretch have two or more copies: a deletion in one copy, so the
 * duplication's.  Sorted, disjoint. */
struct Skipped {
    vector<Interval> v;
    void add(const vector<Interval> &more) { v.insert(v.end(), more.begin(), more.end()); }
    void finish() {
        sort(v.begin(), v.end(), [](const Interval &a, const Interval &b) {
            return a.seq != b.seq ? a.seq < b.seq : a.start < b.start;
        });
        size_t n = 0;
        for (const Interval &x : v) {
            if (n && v[n - 1].seq == x.seq && x.start <= v[n - 1].end) v[n - 1].end = max(v[n - 1].end, x.end);
            else v[n++] = x;
        }
        v.resize(n);
    }
    /* [a, b) of sequence seq cut where it enters and leaves the stretches: f(x, y, in) */
    void split(uint32_t seq, int64_t a, int64_t b, const function<bool(int64_t, int64_t, bool)> &f) const {
        auto it = lower_bound(v.begin(), v.end(), Interval{seq, 0, a, false}, [](const Interval &x, const Interval &key) {
            return x.seq != key.seq ? x.seq < key.seq : x.end <= key.end;
        });
        int64_t pos = a;
        for (; it != v.end() && it->seq == seq && it->start < b && pos < b; ++it) {
            const int64_t s = max(it->start, pos), e = min(it->end, b);
            if (s >= e) continue;
            if (s > pos && !f(pos, s, false)) return;
            if (!f(s, e, true)) return;
            pos = e;
        }
        if (pos < b) f(pos, b, false);
    }
};

/* The parent bases of [lo, hi) of sequence seq by class, in order: single copy (one copy,
 * not skipped inside a duplication: cls 1), duplicated (two or more copies, or skipped
 * inside a duplication: cls 2), or neither (no copy: cls 0), each stretch with its most
 * copies: visit(a, b, cls, k) until it returns false. */
void sweepClasses(CursorCache &cursors, const Genome *child, const Skipped &skipped, uint32_t seq, int64_t lo, int64_t hi,
                  const function<bool(int64_t, int64_t, int, size_t)> &visit) {
    sweepCopies(cursors, child, seq, lo, hi, [&](int64_t a, int64_t b, size_t k) {
        if (k != 1) return visit(a, b, k == 0 ? 0 : 2, k);
        bool go = true;
        skipped.split(seq, a, b, [&](int64_t x, int64_t y, bool in) { return go = visit(x, y, in ? 2 : 1, 1); });
        return go;
    });
}

/* Whether a base of [lo, hi) of parent sequence seq is single copy. */
bool hasSingleCopy(CursorCache &cursors, const Genome *child, const Skipped &skipped, uint32_t seq, int64_t lo, int64_t hi) {
    bool found = false;
    if (lo < hi)
        sweepClasses(cursors, child, skipped, seq, lo, hi, [&](int64_t, int64_t, int cls, size_t) {
            found = cls == 1;
            return !found;
        });
    return found;
}

/* Whether single-copy b, after a along the child, continues a's chain: the same child and
 * parent sequence and strand, further on along the parent, past no single-copy base. */
bool chains(CursorCache &cursors, const Genome *child, const Skipped &skipped, const Coarse &a, const Coarse &b) {
    if (a.cseq != b.cseq || a.pseq != b.pseq || a.reversed != b.reversed) return false;
    if (!a.reversed) return b.pStart >= a.pEnd && !hasSingleCopy(cursors, child, skipped, a.pseq, a.pEnd, b.pStart);
    return b.pEnd <= a.pStart && !hasSingleCopy(cursors, child, skipped, a.pseq, b.pEnd, a.pStart);
}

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
    vector<Coarse> coarse;      /* in child order */
    vector<Interval> skipped;   /* forward jumps' stretches inside duplications */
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

/* One piece of a child genome: its junctions and aligned pairs (window), or its aligned
 * bases by class, as coarse pieces (classWindow, once the stretches skipped inside
 * duplications are known). */
class ChildWalk {
  public:
    ChildWalk(const Genome *child, bool dna, DnaReader &dnaReader, CursorCache &cursors, bool lines, ItemOut &out,
              const Skipped *skipped = nullptr)
        : _child(child), _parent(child->parent()), _f(child->hgn()), _dna(dna), _dnaReader(dnaReader), _cursors(cursors),
          _lines(lines), _out(out), _skipped(skipped) {}

    /* the coarse pieces of the runs starting in [lo, hi) of child sequence seq */
    void classWindow(uint32_t seq, int64_t lo, int64_t hi) {
        _seq = seq;
        const lmap_member *m = lmap_member_at(_f, 0, seq);
        if (!(m->axis_max > m->axis_min)) return;
        CursorPtr c = openCursor(_child, 0, seq);
        lmap_hit h;
        int rc = lmap_cursor_seek(c.get(), lo, hi);
        while (rc == 0 && (rc = lmap_cursor_next(c.get(), &h)) == 1) {
            rc = 0;
            if (h.a >= lo) classes(h);
        }
        if (rc < 0) throw runtime_error("cannot read " + _child->name() + "'s genome file");
    }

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
    const Skipped *_skipped;
    uint32_t _seq = 0;
    string _pbuf, _cbuf;
    struct Cls {   /* a stretch of a run's parent bases of one class */
        int64_t lo, hi;
        bool dup;
        size_t k;
    };
    vector<Cls> _cls;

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

    /* h cut where its parent bases change from one copy to more, into the item's coarse
     * pieces: consecutive single-copy pieces that chain are one, and so are consecutive
     * duplicated pieces */
    void classes(const lmap_hit &h) {
        vector<Cls> &cls = _cls;
        cls.clear();
        sweepClasses(_cursors, _child, *_skipped, h.b_member, h.b, h.b + h.len, [&](int64_t a, int64_t b, int c, size_t k) {
            const bool dup = c == 2;
            if (!cls.empty() && cls.back().dup == dup && cls.back().hi == a) {
                cls.back().hi = b;
                cls.back().k = max(cls.back().k, k);
            } else {
                cls.push_back(Cls{a, b, dup, k});
            }
            return true;
        });
        for (size_t i = 0; i < cls.size(); i++) {   /* in child order */
            const Cls &c = h.strand ? cls[cls.size() - 1 - i] : cls[i];
            const int64_t cs = h.strand ? h.a + (h.b + h.len - c.hi) : h.a + (c.lo - h.b);
            Coarse p;
            p.cseq = _seq;
            p.cStart = cs;
            p.cEnd = cs + (c.hi - c.lo);
            p.dup = c.dup;
            p.pseq = h.b_member;
            p.pStart = c.lo;
            p.pEnd = c.hi;
            p.reversed = h.strand != 0;
            p.maxCopies = (uint32_t)c.k;
            piece(std::move(p));
        }
    }

    void piece(Coarse p) {
        vector<Coarse> &v = _out.coarse;
        Coarse *last = v.empty() || v.back().cseq != p.cseq ? nullptr : &v.back();
        if (p.dup) {
            const Interval iv{p.pseq, p.pStart, p.pEnd, p.reversed};
            if (last && last->dup) {
                last->cEnd = p.cEnd;
                last->maxCopies = max(last->maxCopies, p.maxCopies);
                last->pieces.push_back(iv);
            } else {
                p.pieces.push_back(iv);
                v.push_back(std::move(p));
            }
        } else if (last && !last->dup && chains(_cursors, _child, *_skipped, *last, p)) {
            last->cEnd = p.cEnd;
            if (p.reversed) last->pStart = p.pStart;
            else last->pEnd = p.pEnd;
        } else {
            v.push_back(std::move(p));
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
                    if (lo > 0 && copiesAt(from.seq, lo - 1) >= 2 && copiesAt(from.seq, hi) >= 2)
                        _out.skipped.push_back(Interval{from.seq, lo, hi, false});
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

    size_t copiesAt(uint32_t seq, int64_t pos) {
        size_t k = 0;
        if (pos < _parent->sequenceLength(seq))
            sweepCopies(_cursors, _child, seq, pos, pos + 1, [&](int64_t, int64_t, size_t n) {
                k = n;
                return false;
            });
        return k;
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

/* One branch's single-copy blocks and duplicated stretches, from its coarse pieces in
 * child order (each item's after the one before): the chains across duplicated pieces
 * and across items.  onDup(stretch, type) as each duplicated stretch is closed, in child
 * order; blocks, in child order, when finished. */
class Chainer {
  public:
    Chainer(const Genome *child, CursorCache &cursors, const Skipped &skipped,
            const function<void(const Coarse &, const char *)> &onDup)
        : _child(child), _cursors(cursors), _skipped(skipped), _onDup(onDup) {}

    void feed(Coarse &&c) {
        if ((_haveBlock && c.cseq != _block.cseq) || (_haveDup && c.cseq != _dup.cseq)) closeSequence();
        if (c.dup) {
            if (_haveDup) {
                _dup.cEnd = c.cEnd;
                _dup.maxCopies = max(_dup.maxCopies, c.maxCopies);
                _dup.pieces.insert(_dup.pieces.end(), c.pieces.begin(), c.pieces.end());
            } else {
                _dup = std::move(c);
                _haveDup = true;
            }
            return;
        }
        if (_haveBlock && chains(_cursors, _child, _skipped, _block, c)) {
            if (_haveDup) closeDup(&_block, &c);
            _block.cEnd = c.cEnd;
            if (c.reversed) _block.pStart = c.pStart;
            else _block.pEnd = c.pEnd;
            return;
        }
        if (_haveDup) {   /* between two blocks (or before the sequence's first) */
            closeDup(nullptr, nullptr);
            if (_haveBlock) _block.dupAfter = true;
            c.dupBefore = true;
        }
        if (_haveBlock) blocks.push_back(std::move(_block));
        _block = std::move(c);
        _haveBlock = true;
    }
    void finish() { closeSequence(); }

    vector<Coarse> blocks;

  private:
    const Genome *_child;
    CursorCache &_cursors;
    const Skipped &_skipped;
    function<void(const Coarse &, const char *)> _onDup;
    bool _haveBlock = false, _haveDup = false;
    Coarse _block, _dup;

    void closeSequence() {
        if (_haveDup) {
            closeDup(nullptr, nullptr);
            if (_haveBlock) _block.dupAfter = true;
        }
        if (_haveBlock) blocks.push_back(std::move(_block));
        _haveBlock = false;
    }
    /* the pending duplicated stretch, between single-copy pieces left and right that chain
     * (or not: null) */
    void closeDup(const Coarse *left, const Coarse *right) {
        _haveDup = false;
        const vector<Interval> &v = _dup.pieces;
        vector<Interval> sorted(v);
        sort(sorted.begin(), sorted.end(), [](const Interval &a, const Interval &b) {
            return a.seq != b.seq ? a.seq < b.seq : a.start < b.start;
        });
        for (size_t i = 1; i < sorted.size(); i++)
            if (sorted[i].seq == sorted[i - 1].seq && sorted[i].start < sorted[i - 1].end) {
                _onDup(_dup, "tandem");
                return;
            }
        bool inPlace = left && right;
        for (size_t i = 0; inPlace && i < v.size(); i++) {
            const Interval &p = v[i];
            const int64_t before = i ? (left->reversed ? v[i - 1].start : v[i - 1].end) : (left->reversed ? left->pStart : left->pEnd);
            inPlace = p.seq == left->pseq && p.reversed == left->reversed && (left->reversed ? p.end <= before : p.start >= before);
        }
        if (inPlace) inPlace = left->reversed ? right->pEnd <= v.back().start : v.back().end <= right->pStart;
        _onDup(_dup, inPlace ? "inPlace" : "dispersed");
    }
};

/* What the rearrangements of a branch come to. */
struct RearrangementCounts {
    uint64_t inversions = 0, translocations = 0, transpositions = 0, complex = 0, dcj = 0, nearDup = 0;
};

/* A point of the parent, between bases pos - 1 and pos of sequence seq, and the side a
 * block lies on: right (the block starts there) or left (it ends there). */
struct HalfPoint {
    uint32_t seq;
    int64_t pos;
    bool right;
    bool operator<(const HalfPoint &o) const {
        return seq != o.seq ? seq < o.seq : pos != o.pos ? pos < o.pos : right < o.right;
    }
    bool operator==(const HalfPoint &o) const { return seq == o.seq && pos == o.pos && right == o.right; }
};
/* Two points of the parent that a child joins (two consecutive blocks along a child
 * sequence), the lesser first. */
struct Join {
    HalfPoint a, b;
    bool operator<(const Join &o) const { return a == o.a ? b < o.b : a < o.a; }
    bool operator==(const Join &o) const { return a == o.a && b == o.b; }
};

/* The adjacency graph of a branch's blocks (in child order): its components, counted, and
 * each one's child adjacencies and child sequence ends as lines (with a component number,
 * in child order of first appearance) when lines is given; its joins when joins is given
 * (a block end with no block beyond it on its parent sequence put at the sequence's end).
 * Block b's ends are 2b (its start on the parent) and 2b + 1. */
RearrangementCounts rearrangements(const vector<Coarse> &blocks, const Genome *child, string *lines, vector<Join> *joins) {
    const Genome *parent = child->parent();
    const size_t n = blocks.size();
    vector<int64_t> cp(2 * n, -1), pp(2 * n, -1);   /* each end's neighbour along the child, the parent */
    auto left = [&](size_t i) { return (int64_t)(blocks[i].reversed ? 2 * i + 1 : 2 * i); };
    auto right = [&](size_t i) { return (int64_t)(blocks[i].reversed ? 2 * i : 2 * i + 1); };
    for (size_t i = 0; i + 1 < n; i++)
        if (blocks[i].cseq == blocks[i + 1].cseq) {
            cp[(size_t)right(i)] = left(i + 1);
            cp[(size_t)left(i + 1)] = right(i);
        }
    vector<size_t> order(n);
    for (size_t i = 0; i < n; i++) order[i] = i;
    sort(order.begin(), order.end(), [&](size_t a, size_t b) {
        return blocks[a].pseq != blocks[b].pseq ? blocks[a].pseq < blocks[b].pseq : blocks[a].pStart < blocks[b].pStart;
    });
    for (size_t k = 0; k + 1 < n; k++) {
        const size_t a = order[k], b = order[k + 1];
        if (blocks[a].pseq != blocks[b].pseq) continue;
        if (blocks[a].pEnd > blocks[b].pStart)
            throw runtime_error("internal error: two single-copy blocks of " + child->name() + " overlap on its parent");
        pp[2 * a + 1] = (int64_t)(2 * b);
        pp[2 * b] = (int64_t)(2 * a + 1);
    }
    if (joins) {
        auto half = [&](size_t v) {
            const Coarse &b = blocks[v / 2];
            const bool low = v % 2 == 0;
            HalfPoint h{b.pseq, low ? b.pStart : b.pEnd, low};
            if (pp[v] < 0) h.pos = low ? 0 : parent->sequenceLength(b.pseq);
            return h;
        };
        for (size_t v = 0; v < 2 * n; v++)
            if (cp[v] > (int64_t)v) {
                Join j{half(v), half((size_t)cp[v])};
                if (j.b < j.a) swap(j.a, j.b);
                joins->push_back(j);
            }
    }

    struct Component {
        const char *type = "complex";
        bool cycle = false, event = true, nearDup = false;
        size_t ends = 0, blocks = 0;
        uint64_t dcj = 0;
        int64_t number = -1;   /* in the lines */
    };
    vector<Component> comps;
    vector<int64_t> compOf(2 * n, -1);
    vector<size_t> ends;
    auto describe = [&](bool cycle, int telomeres /* 0, or the path's ends: 1 child + parent, 2 same */) {
        Component c;
        c.cycle = cycle;
        c.ends = ends.size();
        set<size_t> bs;
        set<uint32_t> ps, cs;
        bool allRev = true, allFwd = true;
        for (size_t v : ends) {
            const Coarse &b = blocks[v / 2];
            bs.insert(v / 2);
            ps.insert(b.pseq);
            cs.insert(b.cseq);
            (b.reversed ? allFwd : allRev) = false;
        }
        c.blocks = bs.size();
        const size_t x = c.ends;
        if (cycle) {
            if (x == 2) throw runtime_error("internal error: two blocks of " + child->name() + " that should be one");
            c.dcj = x / 2 - 1;
            if (x == 4 && ps.size() == 1 && cs.size() == 1) c.type = "inversion";
            else if (x == 4 && ps.size() == 2 && cs.size() == 2) c.type = "translocation";
            else if (x == 6 && ps.size() == 1 && cs.size() == 1 && (allRev || allFwd)) c.type = "transposition";
        } else {
            c.dcj = telomeres == 1 ? (x - 1) / 2 : x / 2;
        }
        return c;
    };
    /* paths, from an end that is a sequence end (x 1: one that is both, alone) */
    for (size_t v = 0; v < 2 * n; v++) {
        if (compOf[v] >= 0 || (cp[v] >= 0 && pp[v] >= 0)) continue;
        ends.clear();
        size_t cur = v;
        bool viaChild = cp[v] >= 0;
        const bool startParentEnd = viaChild;   /* no parent neighbour: a parent sequence end */
        bool arrivedViaChild = false;
        for (;;) {
            compOf[cur] = (int64_t)comps.size();
            ends.push_back(cur);
            const int64_t next = viaChild ? cp[cur] : pp[cur];
            if (next < 0) break;
            arrivedViaChild = viaChild;
            cur = (size_t)next;
            viaChild = !viaChild;
        }
        if (ends.size() == 1) {   /* a sequence end of both: conserved */
            Component c;
            c.event = false;
            c.type = "";
            c.ends = 1;
            comps.push_back(c);
            continue;
        }
        const bool endParentEnd = arrivedViaChild;   /* arrived along the child: no parent neighbour */
        Component c = describe(false, startParentEnd == endParentEnd ? 2 : 1);
        if (ends.size() == 2 && startParentEnd && endParentEnd) {
            c.type = "contigJoin";
            c.event = false;
        } else if (ends.size() == 2 && !startParentEnd && !endParentEnd) {
            c.type = "childBreak";
            c.event = false;
        }
        comps.push_back(c);
    }
    for (size_t v = 0; v < 2 * n; v++) {   /* the rest: cycles */
        if (compOf[v] >= 0) continue;
        ends.clear();
        size_t cur = v;
        bool viaChild = true;
        do {
            compOf[cur] = (int64_t)comps.size();
            ends.push_back(cur);
            cur = (size_t)(viaChild ? cp[cur] : pp[cur]);
            viaChild = !viaChild;
        } while (cur != v);
        comps.push_back(describe(true, 0));
    }

    /* duplicated bases in a component's child gaps (or past its child sequence ends) */
    for (size_t i = 0; i < n; i++) {
        const Coarse &b = blocks[i];
        if (b.dupBefore) comps[(size_t)compOf[(size_t)left(i)]].nearDup = true;
        if (b.dupAfter) comps[(size_t)compOf[(size_t)right(i)]].nearDup = true;
    }
    RearrangementCounts counts;
    for (const Component &c : comps) {
        if (c.ends < 2) continue;
        if (c.event) counts.dcj += c.dcj;
        if (c.event && c.nearDup) counts.nearDup++;
        if (!strcmp(c.type, "inversion")) counts.inversions++;
        else if (!strcmp(c.type, "translocation")) counts.translocations++;
        else if (!strcmp(c.type, "transposition")) counts.transpositions++;
        else if (!strcmp(c.type, "complex")) counts.complex++;
    }
    if (!lines) return counts;
    int64_t numbered = 0;
    char buf[160];
    auto side = [&](const Coarse *b, bool exit) {
        if (!b) return string("\t.\t.\t.");
        const int64_t pos = (b->reversed == exit) ? b->pStart : b->pEnd;
        snprintf(buf, sizeof buf, "\t%lld\t%c", (long long)pos, b->reversed ? '-' : '+');
        return "\t" + string(parent->sequenceName(b->pseq)) + buf;
    };
    auto line = [&](int64_t end, uint32_t cseq, int64_t start, int64_t stop, const Coarse *from, const Coarse *to) {
        Component &c = comps[(size_t)compOf[(size_t)end]];
        if (c.ends < 2) return;
        if (c.number < 0) c.number = numbered++;
        snprintf(buf, sizeof buf, "\t%lld\t%lld\t%s\t", (long long)start, (long long)stop, c.type);
        string s = child->sequenceName(cseq) + string(buf) + child->name();
        snprintf(buf, sizeof buf, "\t%lld\t%s\t%zu\t%zu\t%llu\t%d", (long long)c.number, c.cycle ? "cycle" : "path", c.ends,
                 c.blocks, (unsigned long long)c.dcj, c.nearDup ? 1 : 0);
        s += buf;
        s += side(from, true);
        s += side(to, false);
        *lines += s + "\n";
    };
    for (size_t i = 0; i < n; i++) {
        const Coarse &b = blocks[i];
        if (i == 0 || blocks[i - 1].cseq != b.cseq) line(left(i), b.cseq, 0, b.cStart, nullptr, &b);
        if (i + 1 < n && blocks[i + 1].cseq == b.cseq) line(right(i), b.cseq, b.cEnd, blocks[i + 1].cStart, &b, &blocks[i + 1]);
        else line(right(i), b.cseq, b.cEnd, child->sequenceLength(b.cseq), &b, nullptr);
    }
    return counts;
}
}

int main_mutations(int argc, char **argv) {
    return runCommand("mutations", [&]() {
        string genomesOpt, eventsPath, parentEventsPath, spectraPath, substitutionsPath, blocksPath, rearrangementsPath,
            duplicationsPath, ancestorsPath, ancestorJoinsPath;
        int64_t threads = 1, chunk = 10 << 20;
        enum {
            GENOMES = 1000, EVENTS, PARENT_EVENTS, SPECTRA, SUBSTITUTIONS, BLOCKS, REARRANGEMENTS, DUPLICATIONS, ANCESTORS,
            ANCESTOR_JOINS, THREADS, CHUNK
        };
        static const option longOpts[] = {{"genomes", required_argument, nullptr, GENOMES},
                                          {"events", required_argument, nullptr, EVENTS},
                                          {"parentEvents", required_argument, nullptr, PARENT_EVENTS},
                                          {"spectra", required_argument, nullptr, SPECTRA},
                                          {"substitutions", required_argument, nullptr, SUBSTITUTIONS},
                                          {"blocks", required_argument, nullptr, BLOCKS},
                                          {"rearrangements", required_argument, nullptr, REARRANGEMENTS},
                                          {"duplications", required_argument, nullptr, DUPLICATIONS},
                                          {"ancestors", required_argument, nullptr, ANCESTORS},
                                          {"ancestorJoins", required_argument, nullptr, ANCESTOR_JOINS},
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
            case BLOCKS: blocksPath = optarg; break;
            case REARRANGEMENTS: rearrangementsPath = optarg; break;
            case DUPLICATIONS: duplicationsPath = optarg; break;
            case ANCESTORS: ancestorsPath = optarg; break;
            case ANCESTOR_JOINS: ancestorJoinsPath = optarg; break;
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

        Output events(eventsPath), parentEvents(parentEventsPath), spectra(spectraPath), substitutions(substitutionsPath),
            blocksOut(blocksPath), rearrangementsOut(rearrangementsPath), duplications(duplicationsPath),
            ancestorsOut(ancestorsPath), ancestorJoins(ancestorJoinsPath);
        if (events)
            events.put("#chrom\tstart\tend\ttype\tgenome\tfromSeq\tfromPos\tfromStrand\ttoSeq\ttoPos\ttoStrand\tinserted\tdeleted\n");
        if (parentEvents) parentEvents.put("#chrom\tstart\tend\ttype\tgenome\tcopies\n");
        if (spectra) spectra.put("genome\ttype\tinserted\tdeleted\tcount\n");
        if (substitutions) substitutions.put("genome\tparentBase\tchildBase\tcount\n");
        if (blocksOut) blocksOut.put("#chrom\tstart\tend\tgenome\tparentSeq\tparentStart\tparentEnd\tstrand\n");
        if (rearrangementsOut)
            rearrangementsOut.put("#chrom\tstart\tend\ttype\tgenome\tcomponent\tshape\tends\tblocks\tdcj\tnearDup\tfromSeq\tfromPos\t"
                                  "fromStrand\ttoSeq\ttoPos\ttoStrand\n");
        if (duplications)
            duplications.put("#chrom\tstart\tend\ttype\tgenome\tparentSeq\tparentStart\tparentEnd\tstrand\tcopies\tpieces\n");
        if (ancestorsOut) ancestorsOut.put("genome\tchildren\tsequences\tchildJoins\tmissedJoins\tunsupportedJoins\n");
        if (ancestorJoins) ancestorJoins.put("#chrom\tstart\tend\ttype\tgenome\tfromSeq\tfromPos\tfromStrand\ttoSeq\ttoPos\ttoStrand\n");
        cout << "genome\tparent\tbranchLength\tchildBases\tparentBases\talignedBases\tinsertedBases\tdeletedBases\t"
                "duplicatedBases\tgainedCopies\tmatches\ttransitions\ttransversions\tnPairs\tinsertions\tinsertionBases\t"
                "deletions\tdeletionBases\treplacements\treplacementInserted\treplacementDeleted\tforwardJumps\t"
                "backwardJumps\tstrandChanges\tsequenceChanges\tcontigJoins\tchildEndsInside\tunalignedSequences\t"
                "deletedSequences\tsingleCopyBlocks\tinversions\ttranslocations\ttranspositions\tcomplexRearrangements\t"
                "rearrangementDCJ\trearrangementsNearDuplications\ttandemDuplications\tinPlaceCopies\tdispersedCopies\n";

        vector<unique_ptr<DnaReader>> dnaReaders;
        vector<unique_ptr<CursorCache>> cursors;
        for (int64_t w = 0; w < threads; w++) {
            dnaReaders.emplace_back(new DnaReader(aln));
            cursors.emplace_back(new CursorCache());
        }

        /* Pass 1: junctions, pairs and copy numbers; the table's first columns, and the
         * stretches each branch's forward jumps skip inside duplications */
        vector<string> rowText(branches.size());
        vector<Skipped> skipped(branches.size());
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
                skipped[it.branch].add(out.skipped);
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
                skipped[it.branch].finish();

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
                string &line = rowText[it.branch];
                for (size_t j = 0; j < row.size(); j++) line += (j ? "\t" : "") + row[j];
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

        /* Pass 2: the child's aligned bases by class, chained into blocks and duplicated
         * stretches; the rearrangements; the table's rows */
        vector<Item> classItems;
        for (const Item &it : items)
            if (!it.parentSide) classItems.push_back(it);
        for (size_t b = 0, k = 0; b < branches.size(); b++) {   /* every branch's last piece */
            while (k < classItems.size() && classItems[k].branch == b) k++;
            if (k == 0 || classItems[k - 1].branch != b) classItems.insert(classItems.begin() + (ptrdiff_t)k++, Item{b, false, 0, 0, false});
            classItems[k - 1].last = true;
        }
        CursorCache chainCursors;
        unique_ptr<Chainer> chainer;
        const bool wantJoins = ancestorsOut || ancestorJoins;
        vector<vector<Join>> joinsOf(branches.size());   /* each branch's distinct joins, sorted */
        uint64_t tandem = 0, inPlace = 0, dispersed = 0;
        auto onDup = [&](const Coarse &d, const char *type) {
            (!strcmp(type, "tandem") ? tandem : !strcmp(type, "inPlace") ? inPlace : dispersed)++;
            if (!duplications) return;
            bool oneSeq = true, oneStrand = true;
            int64_t lo = d.pieces[0].start, hi = d.pieces[0].end;
            for (const Interval &p : d.pieces) {
                oneSeq &= p.seq == d.pieces[0].seq;
                oneStrand &= p.reversed == d.pieces[0].reversed;
                lo = min(lo, p.start);
                hi = max(hi, p.end);
            }
            char buf[96];
            snprintf(buf, sizeof buf, "\t%lld\t%lld\t%s\t", (long long)d.cStart, (long long)d.cEnd, type);
            string s = child->sequenceName(d.cseq) + string(buf) + child->name();
            if (oneSeq) {
                snprintf(buf, sizeof buf, "\t%lld\t%lld", (long long)lo, (long long)hi);
                s += "\t" + string(parent->sequenceName(d.pieces[0].seq)) + buf;
            } else {
                s += "\t.\t.\t.";
            }
            s += oneStrand ? (d.pieces[0].reversed ? "\t-" : "\t+") : "\t.";
            duplications.put(s + "\t" + to_string(d.maxCopies) + "\t" + to_string(d.pieces.size()) + "\n");
        };
        orderedParallel<ItemOut>(
            classItems.size(), (int)threads,
            [&](size_t k, int w) {
                const Item &it = classItems[k];
                const Genome *g = branches[it.branch];
                ItemOut out;
                ChildWalk walk(g, false, *dnaReaders[(size_t)w], *cursors[(size_t)w], false, out, &skipped[it.branch]);
                forSequences(g, it.lo, it.hi, [&](uint32_t s, int64_t lo, int64_t hi) { walk.classWindow(s, lo, hi); });
                return out;
            },
            [&](size_t k, ItemOut &out) {
                const Item &it = classItems[k];
                child = branches[it.branch];
                parent = child->parent();
                if (!chainer) chainer.reset(new Chainer(child, chainCursors, skipped[it.branch], onDup));
                for (Coarse &c : out.coarse) chainer->feed(std::move(c));
                if (!it.last) return;
                chainer->finish();
                string rlines;
                vector<Join> &joins = joinsOf[it.branch];
                const RearrangementCounts rc =
                    rearrangements(chainer->blocks, child, rearrangementsOut ? &rlines : nullptr, wantJoins ? &joins : nullptr);
                sort(joins.begin(), joins.end());
                joins.erase(unique(joins.begin(), joins.end()), joins.end());
                if (rearrangementsOut) rearrangementsOut.put(rlines);
                if (blocksOut)
                    for (const Coarse &b : chainer->blocks) {
                        char buf[128];
                        snprintf(buf, sizeof buf, "\t%lld\t%lld\t", (long long)b.cStart, (long long)b.cEnd);
                        string line = child->sequenceName(b.cseq) + string(buf) + child->name() + "\t" + parent->sequenceName(b.pseq);
                        snprintf(buf, sizeof buf, "\t%lld\t%lld\t%c\n", (long long)b.pStart, (long long)b.pEnd, b.reversed ? '-' : '+');
                        blocksOut.put(line + buf);
                    }
                const vector<uint64_t> more = {chainer->blocks.size(), rc.inversions, rc.translocations, rc.transpositions,
                                               rc.complex, rc.dcj, rc.nearDup, tandem, inPlace, dispersed};
                string line = rowText[it.branch];
                for (uint64_t v : more) line += "\t" + fmtCount(v);
                cout << line << "\n";
                chainer.reset();
                tandem = inPlace = dispersed = 0;
            });

        /* Ancestors: the joins every child has (all of whose branches are done) */
        if (wantJoins) {
            map<string, size_t> branchOf;
            for (size_t b = 0; b < branches.size(); b++) branchOf[branches[b]->name()] = b;
            for (const GenomeEntry &e : aln.manifest().genomes) {
                vector<size_t> kids;
                bool all = true;
                for (const GenomeEntry &k : aln.manifest().genomes) {
                    if (k.parent != e.name) continue;
                    auto f = branchOf.find(k.name);
                    if (f == branchOf.end()) all = false;
                    else kids.push_back(f->second);
                }
                if (!all || kids.size() < 2) continue;
                const Genome *anc = aln.genome(e.name);
                vector<Join> shared = joinsOf[kids[0]];
                for (size_t i = 1; i < kids.size(); i++) {
                    vector<Join> both;
                    set_intersection(shared.begin(), shared.end(), joinsOf[kids[i]].begin(), joinsOf[kids[i]].end(),
                                     back_inserter(both));
                    shared.swap(both);
                }
                auto atEnd = [&](const HalfPoint &h) { return h.pos == (h.right ? 0 : anc->sequenceLength(h.seq)); };
                uint64_t missed = 0;
                for (const Join &j : shared) {
                    const bool m = atEnd(j.a) && atEnd(j.b);
                    missed += m;
                    if (!ancestorJoins) continue;
                    char buf[160];
                    const string from = anc->sequenceName(j.a.seq), to = anc->sequenceName(j.b.seq);
                    snprintf(buf, sizeof buf, "\t%lld\t%lld\t%s\t", (long long)j.a.pos, (long long)j.a.pos,
                             m ? "missedJoin" : "unsupportedJoin");
                    string s = from + buf + anc->name() + "\t" + from;
                    snprintf(buf, sizeof buf, "\t%lld\t%c\t", (long long)j.a.pos, j.a.right ? '-' : '+');
                    s += buf + to;
                    snprintf(buf, sizeof buf, "\t%lld\t%c\n", (long long)j.b.pos, j.b.right ? '+' : '-');
                    ancestorJoins.put(s + buf);
                }
                if (!ancestorsOut) continue;
                string names, counts;
                for (size_t i = 0; i < kids.size(); i++) {
                    names += (i ? "," : "") + branches[kids[i]]->name();
                    counts += (i ? "," : "") + fmtCount(joinsOf[kids[i]].size());
                }
                ancestorsOut.put(anc->name() + "\t" + names + "\t" + fmtCount(anc->numSequences()) + "\t" + counts + "\t" +
                                 fmtCount(missed) + "\t" + fmtCount(shared.size() - missed) + "\n");
            }
        }
        events.close();
        parentEvents.close();
        spectra.close();
        substitutions.close();
        blocksOut.close();
        rearrangementsOut.close();
        duplications.close();
        ancestorsOut.close();
        ancestorJoins.close();
        cout.flush();
        if (!cout) throw runtime_error("write failed");
        return 0;
    });
}
}
