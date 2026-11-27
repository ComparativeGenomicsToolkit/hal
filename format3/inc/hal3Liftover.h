/*
 * HAL format 3: liftover.
 *
 * Two layers.
 *
 * liftInterval maps an interval of one genome to another through the tree: up each
 * branch to the lowest common ancestor with an axis-a query on the genome's .hgn (a
 * base has at most one parent), then down each branch with an axis-b query on the
 * child's .hgn (every child copy of a parent base -- paralogy -- or with dupes off only
 * the copy with the smallest child genome coordinate, HAL's canonical paralog).  The
 * result is the aligned base pairs, as pieces.  These are HAL's mapUp / mapDown /
 * mapSelf semantics, on maximal runs rather than segments.
 *
 * Writing BED as halLiftover does is in hal3BedLiftover.h.
 */
#ifndef _HAL3LIFTOVER_H
#define _HAL3LIFTOVER_H

#include "hal3Alignment.h"

#include <list>
#include <functional>
#include <map>
#include <set>
#include <string>
#include <tuple>
#include <unordered_map>
#include <vector>

namespace hal3 {

/* [srcStart, srcStart+length) of the source sequence pairs with [tgtStart, ...) of
 * target sequence tgtSeq; reversed pairs srcStart+i with tgtStart+length-1-i. */
struct LiftPiece {
    int64_t srcStart;
    uint32_t tgtSeq;
    int64_t tgtStart;
    int64_t length;
    bool reversed;
};

/* Open liftmap cursors kept between queries.  Each caches the chunks it decodes, so
 * nearby queries -- the pieces of one interval, neighbouring BED lines -- decode each
 * chunk once instead of once per query.  Least recently used cursors are closed past
 * maxCursors.  Not thread-safe: one per thread. */
class CursorCache {
  public:
    explicit CursorCache(size_t bytesPerCursor = (size_t)8 << 20, size_t maxCursors = 64);
    ~CursorCache();
    CursorCache(const CursorCache &) = delete;
    CursorCache &operator=(const CursorCache &) = delete;
    /* The runs of member m of `axis` of g's .hgn overlapping [lo, hi), clipped to it
     * (clip false: whole). */
    void query(const Genome *g, int axis, uint32_t m, int64_t lo, int64_t hi, std::vector<lmap_hit> &out, bool clip = true);

  private:
    typedef std::tuple<lmap_file *, int, uint32_t> Key;
    struct KeyHash {
        size_t operator()(const Key &k) const {
            return std::hash<const void *>()(std::get<0>(k)) ^ ((size_t)std::get<2>(k) * 2 + (size_t)std::get<1>(k)) * 0x9e3779b97f4a7c15ULL;
        }
    };
    struct Entry {
        lmap_cursor *cursor;
        std::list<Key>::iterator use;   /* its place in _lru */
    };
    size_t _bytes, _max;
    std::list<Key> _lru;                /* most recently used first */
    std::unordered_map<Key, Entry, KeyHash> _open;
};

/* One branch at a time.  A piece relates a source interval to an interval of the
 * genome currently reached (tgtSeq, tgtStart); these carry pieces over one branch.
 *
 * liftUpBranch: from g to its parent.  The parts with no parent position go to
 * *unmapped (still in g's coordinates) when it is given.  canonicalOnly (--noDupes
 * walks): a base goes up only if it is the canonical copy of its parent base (the copy
 * with the smallest child coordinate); other copies stay behind as unmapped.
 *
 * liftDownBranch: from child's parent to child, every copy, or with dupes off the
 * canonical copy of each parent base.
 *
 * liftDownBranchParented: every copy, and from[i] is the index in `in` of the piece
 * out[i] was carried from -- the parent of each of its bases, at the same source
 * position. */
void liftUpBranch(const Genome *g, const std::vector<LiftPiece> &in, std::vector<LiftPiece> &out,
                  std::vector<LiftPiece> *unmapped, CursorCache &cursors, bool canonicalOnly = false);
void liftDownBranch(const Genome *child, bool dupes, const std::vector<LiftPiece> &in, std::vector<LiftPiece> &out,
                    CursorCache &cursors);
void liftDownBranchParented(const Genome *child, const std::vector<LiftPiece> &in, std::vector<LiftPiece> &out,
                            std::vector<int32_t> &from, CursorCache &cursors);

/* The runs of the branch above child, as hits (a: child, b: its parent; a parent
 * sequence's index in the hit is its index in the parent genome).
 *
 * branchByChild: those overlapping [lo, hi) of child sequence seq, in child order -- at
 * most one per base -- clipped to it unless clip is false.
 * branchByParent: those overlapping [lo, hi) of parent sequence seq, in parent order:
 * every copy of each parent base; or with dupes off, the canonical copy (the smallest
 * child coordinate), cut to where it is canonical -- always clipped then.
 * forEachRun: every run of child sequence seq, in child order, streamed (nothing kept). */
void branchByChild(const Genome *child, uint32_t seq, int64_t lo, int64_t hi, bool clip, CursorCache &cursors,
                   std::vector<lmap_hit> &out);
void branchByParent(const Genome *child, uint32_t seq, int64_t lo, int64_t hi, bool dupes, bool clip, CursorCache &cursors,
                    std::vector<lmap_hit> &out);
void forEachRun(const Genome *child, uint32_t seq, const std::function<void(const lmap_hit &)> &visit);

/* The runs of a branch (hits: a the child, b its parent), reduced to the canonical copy
 * of each parent base -- the copy with the smallest child genome coordinate, child
 * sequence m starting at childStart[m] -- each cut to where it is canonical: what
 * branchByParent gives with dupes off, for a whole branch at once.  runs is replaced, in
 * child order (sequence, then position), with the pieces of one run that stay adjacent
 * joined again. */
void keepCanonical(std::vector<lmap_hit> &runs, const std::vector<int64_t> &childStart);

/* Map [start, end) of sequence srcSeq of src to tgt.
 *
 * coalescenceLimit (with dupes; as halLiftover's): an ancestor of the lowest common
 * ancestor M of src and tgt, or M itself (nothing changes).  The source also reaches
 * its paralogs whose lineages meet its own at or below the limit, as HAL finds them:
 * at M and each genome g above it whose parent is the limit or below it, every copy in
 * g of the parent bases of the source's ancestral bases there (and those bases with no
 * parent, as themselves) is carried back down to M through the canonical copy of each
 * base only, and the union, at M, goes down to tgt with every copy.
 *
 * Throws std::runtime_error (also for a limit that is neither M nor above it). */
void liftInterval(const Genome *src, uint32_t srcSeq, int64_t start, int64_t end, const Genome *tgt, bool dupes,
                  std::vector<LiftPiece> &out, CursorCache *cursors = nullptr, const Genome *coalescenceLimit = nullptr);
/* Throws std::runtime_error unless limit is null, or the lowest common ancestor of src
 * and tgt, or above it. */
void checkCoalescenceLimit(const Genome *src, const Genome *tgt, const Genome *limit);

}

#endif
