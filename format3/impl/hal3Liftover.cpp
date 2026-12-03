/*
 * HAL format 3: liftover.  See hal3Liftover.h (and hal3BedLiftover.cpp for writing
 * BED as halLiftover does).
 */
#include "hal3Liftover.h"

#include <algorithm>
#include <cassert>
#include <functional>
#include <limits>
#include <memory>
#include <stdexcept>

using namespace std;

namespace hal3 {

/* ---------------------------------------------------------------- mapping */

namespace {

/* The sub-piece of c covering [lo, lo+len) of the current genome, carried to the next
 * genome at [nstart, nstart+len) of sequence nseq, with relative strand s. */
LiftPiece carry(const LiftPiece &c, int64_t lo, int64_t len, uint32_t nseq, int64_t nstart, bool s) {
    int64_t off = c.reversed ? (c.tgtStart + c.length) - (lo + len) : lo - c.tgtStart;
    return LiftPiece{c.srcStart + off, nseq, nstart, len, c.reversed != s};
}

/* The copies of a parent interval [lo, hi) in child -- hits, the axis-b query result --
 * reduced to one per parent base: the copy with the smallest child genome coordinate,
 * which is HAL's canonical paralog in Cactus alignments.  emit(plo, phi, hit) for each
 * stretch of the parent chosen from one hit.  Elementary intervals between hit
 * boundaries are resolved by the concavity of the minimum of lines of slope +-1: if
 * one hit is the minimum at both ends it is throughout, otherwise split. */
void selectCanonical(const Genome *child, const vector<lmap_hit> &hits,
                     const function<void(int64_t, int64_t, const lmap_hit &)> &emit) {
    size_t n = hits.size();
    if (n == 0) return;
    if (n == 1) {
        emit(hits[0].b, hits[0].b + hits[0].len, hits[0]);
        return;
    }
    auto childCoord = [&](const lmap_hit &h, int64_t p) {
        int64_t off = p - h.b;
        return child->sequenceStart(h.a_member) + (h.strand ? h.a + h.len - 1 - off : h.a + off);
    };
    vector<int64_t> cuts;
    for (const lmap_hit &h : hits) {
        cuts.push_back(h.b);
        cuts.push_back(h.b + h.len);
    }
    sort(cuts.begin(), cuts.end());
    cuts.erase(unique(cuts.begin(), cuts.end()), cuts.end());
    auto best = [&](int64_t p) {
        int bi = -1;
        int64_t bv = 0;
        for (size_t k = 0; k < n; k++) {
            const lmap_hit &h = hits[k];
            if (p < h.b || p >= h.b + h.len) continue;
            int64_t v = childCoord(h, p);
            if (bi < 0 || v < bv) {
                bi = (int)k;
                bv = v;
            }
        }
        return bi;
    };
    function<void(int64_t, int64_t)> resolve = [&](int64_t lo, int64_t hi) {
        int k0 = best(lo), k1 = best(hi - 1);
        if (k0 < 0) return;
        if (k0 != k1) {
            int64_t mid = lo + (hi - lo) / 2;
            resolve(lo, mid);
            resolve(mid, hi);
            return;
        }
        emit(lo, hi, hits[k0]);
    };
    for (size_t k = 0; k + 1 < cuts.size(); k++) resolve(cuts[k], cuts[k + 1]);
}

/* Do two clipped hits come from the same run (same child member, strand and diagonal)? */
bool sameRun(const lmap_hit &x, const lmap_hit &y) {
    if (x.a_member != y.a_member || x.b_member != y.b_member || x.strand != y.strand) return false;
    return x.strand ? x.a + x.b + x.len == y.a + y.b + y.len : x.a - x.b == y.a - y.b;
}
}

void liftUpBranch(const Genome *g, const vector<LiftPiece> &in, vector<LiftPiece> &out, vector<LiftPiece> *unmapped,
                  CursorCache &cursors, bool canonicalOnly) {
    out.clear();
    if (unmapped) unmapped->clear();
    vector<lmap_hit> hits, copies;
    for (const LiftPiece &c : in) {
        cursors.query(g, 0, c.tgtSeq, c.tgtStart, c.tgtStart + c.length, hits);   /* sorted on a */
        int64_t pos = c.tgtStart;
        auto keepUnmapped = [&](int64_t lo, int64_t hi) {
            if (unmapped && hi > lo) unmapped->push_back(carry(c, lo, hi - lo, c.tgtSeq, lo, false));
        };
        for (const lmap_hit &h : hits) {
            keepUnmapped(pos, h.a);
            pos = h.a + h.len;
            if (!canonicalOnly) {
                out.push_back(carry(c, h.a, h.len, h.b_member, h.b, h.strand != 0));
                continue;
            }
            /* only where this base is the canonical copy of its parent base; elsewhere
             * the base stays here, as if it had no parent */
            cursors.query(g, 1, h.b_member, h.b, h.b + h.len, copies);
            int64_t upTo = h.a;     /* child coordinates of h handled so far (forward) */
            vector<pair<int64_t, int64_t>> mine;   /* child intervals where h is canonical */
            selectCanonical(g, copies, [&](int64_t plo, int64_t phi, const lmap_hit &k) {
                if (!sameRun(k, h)) return;
                int64_t alo = h.strand ? h.a + (h.b + h.len - phi) : h.a + (plo - h.b);
                mine.push_back({alo, alo + (phi - plo)});
            });
            sort(mine.begin(), mine.end());
            for (auto &m : mine) {
                keepUnmapped(upTo, m.first);
                int64_t blo = h.strand ? h.b + (h.a + h.len - m.second) : h.b + (m.first - h.a);
                out.push_back(carry(c, m.first, m.second - m.first, h.b_member, blo, h.strand != 0));
                upTo = m.second;
            }
            keepUnmapped(upTo, h.a + h.len);
        }
        keepUnmapped(pos, c.tgtStart + c.length);
    }
}

void liftDownBranch(const Genome *child, bool dupes, const vector<LiftPiece> &in, vector<LiftPiece> &out,
                    CursorCache &cursors) {
    out.clear();
    vector<lmap_hit> hits;
    for (const LiftPiece &c : in) {
        cursors.query(child, 1, c.tgtSeq, c.tgtStart, c.tgtStart + c.length, hits);
        if (dupes) {
            for (const lmap_hit &h : hits) out.push_back(carry(c, h.b, h.len, h.a_member, h.a, h.strand != 0));
            continue;
        }
        selectCanonical(child, hits, [&](int64_t lo, int64_t hi, const lmap_hit &h) {
            int64_t off = lo - h.b, len = hi - lo;
            int64_t a = h.strand ? h.a + h.len - off - len : h.a + off;
            out.push_back(carry(c, lo, len, h.a_member, a, h.strand != 0));
        });
    }
}

void liftDownBranchParented(const Genome *child, const vector<LiftPiece> &in, vector<LiftPiece> &out, vector<int32_t> &from,
                            CursorCache &cursors) {
    out.clear();
    from.clear();
    vector<lmap_hit> hits;
    for (size_t i = 0; i < in.size(); i++) {
        const LiftPiece &c = in[i];
        cursors.query(child, 1, c.tgtSeq, c.tgtStart, c.tgtStart + c.length, hits);
        for (const lmap_hit &h : hits) {
            out.push_back(carry(c, h.b, h.len, h.a_member, h.a, h.strand != 0));
            from.push_back((int32_t)i);
        }
    }
}

CursorCache::CursorCache(size_t bytesPerCursor, size_t maxCursors) : _bytes(bytesPerCursor), _max(maxCursors) {}

CursorCache::~CursorCache() {
    for (auto &e : _open) lmap_cursor_close(e.second.cursor);
}

lmap_cursor *CursorCache::cursor(const Genome *g, int axis, uint32_t m) {
    lmap_file *f = g->hgn();
    Key key = make_tuple(f, axis, m);
    auto it = _open.find(key);
    if (it == _open.end()) {
        if (_open.size() >= _max && !_lru.empty()) {
            auto oldest = _open.find(_lru.back());
            lmap_cursor_close(oldest->second.cursor);
            _open.erase(oldest);
            _lru.pop_back();
        }
        lmap_cursor *c = lmap_cursor_open(f, axis, m, nullptr, 0, _bytes);
        if (!c) throw runtime_error("cannot open a cursor on " + g->name());
        _lru.push_front(key);
        it = _open.emplace(key, Entry{c, _lru.begin()}).first;
    } else if (it->second.use != _lru.begin()) {
        _lru.splice(_lru.begin(), _lru, it->second.use);
    }
    return it->second.cursor;
}

void CursorCache::query(const Genome *g, int axis, uint32_t m, int64_t lo, int64_t hi, vector<lmap_hit> &out, bool clip) {
    out.clear();
    lmap_cursor *c = cursor(g, axis, m);
    lmap_hit h, clipped;
    int rc = lmap_cursor_seek(c, lo, hi);
    while (rc == 0 && (rc = lmap_cursor_next(c, &h)) == 1) {
        rc = 0;
        if (!clip) out.push_back(h);
        else if (lmap_hit_clip(&h, axis, lo, hi, &clipped)) out.push_back(clipped);
    }
    if (rc != 0) throw runtime_error("query failed on " + g->name());
}

void CursorCache::scan(const Genome *g, int axis, uint32_t m, int64_t lo, int64_t hi, const function<bool(const lmap_hit &)> &visit) {
    if (lo >= hi) return;
    lmap_cursor *c = cursor(g, axis, m);
    lmap_hit h;
    int rc = lmap_cursor_seek(c, lo, hi);
    while (rc == 0 && (rc = lmap_cursor_next(c, &h)) == 1) {
        rc = 0;
        const int64_t s = axis ? h.b : h.a;
        if (s < hi && s + h.len > lo && !visit(h)) return;
    }
    if (rc != 0) throw runtime_error("query failed on " + g->name());
}

bool CursorCache::any(const Genome *g, int axis, uint32_t m, int64_t lo, int64_t hi) {
    bool found = false;
    scan(g, axis, m, lo, hi, [&](const lmap_hit &) {
        found = true;
        return false;
    });
    return found;
}

void branchByChild(const Genome *child, uint32_t seq, int64_t lo, int64_t hi, bool clip, CursorCache &cursors,
                   vector<lmap_hit> &out) {
    cursors.query(child, 0, seq, lo, hi, out, clip);
}

void branchByParent(const Genome *child, uint32_t seq, int64_t lo, int64_t hi, bool dupes, bool clip, CursorCache &cursors,
                    vector<lmap_hit> &out) {
    if (dupes) {
        cursors.query(child, 1, seq, lo, hi, out, clip);
        return;
    }
    vector<lmap_hit> hits;
    cursors.query(child, 1, seq, lo, hi, hits);
    out.clear();
    selectCanonical(child, hits, [&](int64_t plo, int64_t phi, const lmap_hit &h) {
        lmap_hit c;
        if (lmap_hit_clip(&h, 1, plo, phi, &c)) out.push_back(c);
    });
}

void keepCanonical(vector<lmap_hit> &runs, const vector<int64_t> &childStart) {
    auto childCoord = [&](const lmap_hit &h, int64_t p) {
        int64_t off = p - h.b;
        return childStart[h.a_member] + (h.strand ? h.a + h.len - 1 - off : h.a + off);
    };
    sort(runs.begin(), runs.end(), [](const lmap_hit &x, const lmap_hit &y) {
        return x.b_member != y.b_member ? x.b_member < y.b_member : x.b < y.b;
    });
    vector<lmap_hit> out;
    out.reserve(runs.size());
    vector<size_t> active;
    vector<int64_t> cuts;
    auto keep = [&](const lmap_hit &h, int64_t lo, int64_t hi) {
        lmap_hit c;
        if (lmap_hit_clip(&h, 1, lo, hi, &c)) out.push_back(c);
    };
    for (size_t i = 0, j; i < runs.size(); i = j) {
        /* a cluster: runs connected by overlap on the parent */
        int64_t end = runs[i].b + runs[i].len;
        for (j = i + 1; j < runs.size() && runs[j].b_member == runs[i].b_member && runs[j].b < end; j++)
            end = max(end, runs[j].b + runs[j].len);
        if (j == i + 1) {
            out.push_back(runs[i]);
            continue;
        }
        /* elementary intervals between run ends, each with the runs covering it; in
         * one, the copies' child coordinates are lines of slope +-1, so one that is the
         * least at both ends is the least throughout (selectCanonical's rule) */
        cuts.clear();
        for (size_t k = i; k < j; k++) {
            cuts.push_back(runs[k].b);
            cuts.push_back(runs[k].b + runs[k].len);
        }
        sort(cuts.begin(), cuts.end());
        cuts.erase(unique(cuts.begin(), cuts.end()), cuts.end());
        active.clear();
        size_t next = i;
        for (size_t c = 0; c + 1 < cuts.size(); c++) {
            int64_t lo = cuts[c], hi = cuts[c + 1];
            active.erase(remove_if(active.begin(), active.end(), [&](size_t k) { return runs[k].b + runs[k].len <= lo; }),
                         active.end());
            for (; next < j && runs[next].b <= lo; next++) active.push_back(next);
            if (active.empty()) continue;
            auto best = [&](int64_t p) {
                size_t bk = active[0];
                int64_t bv = childCoord(runs[bk], p);
                for (size_t k : active) {
                    int64_t v = childCoord(runs[k], p);
                    if (v < bv) {
                        bk = k;
                        bv = v;
                    }
                }
                return bk;
            };
            function<void(int64_t, int64_t)> resolve = [&](int64_t l, int64_t h) {
                size_t k0 = best(l), k1 = best(h - 1);
                if (k0 == k1) {
                    keep(runs[k0], l, h);
                    return;
                }
                int64_t mid = l + (h - l) / 2;
                resolve(l, mid);
                resolve(mid, h);
            };
            resolve(lo, hi);
        }
    }
    sort(out.begin(), out.end(), [](const lmap_hit &x, const lmap_hit &y) {
        return x.a_member != y.a_member ? x.a_member < y.a_member : x.a < y.a;
    });
    /* join the pieces of a run that stayed adjacent */
    size_t n = 0;
    for (size_t k = 0; k < out.size(); k++) {
        if (n > 0) {
            lmap_hit &p = out[n - 1];
            const lmap_hit &q = out[k];
            if (p.a_member == q.a_member && p.b_member == q.b_member && p.strand == q.strand && p.a + p.len == q.a &&
                (q.strand ? q.b + q.len == p.b : p.b + p.len == q.b)) {
                if (q.strand) p.b = q.b;
                p.len += q.len;
                continue;
            }
        }
        out[n++] = out[k];
    }
    out.resize(n);
    runs.swap(out);
}

void forEachRun(const Genome *child, uint32_t seq, const function<void(const lmap_hit &)> &visit) {
    unique_ptr<lmap_cursor, void (*)(lmap_cursor *)> c(lmap_cursor_open(child->hgn(), 0, seq, nullptr, 0, 0), lmap_cursor_close);
    if (!c) throw runtime_error("cannot read " + child->name() + "'s genome file");
    lmap_hit h;
    int rc = lmap_cursor_seek(c.get(), 0, child->sequenceLength(seq));
    while (rc == 0 && (rc = lmap_cursor_next(c.get(), &h)) == 1) {
        rc = 0;
        visit(h);
    }
    if (rc != 0) throw runtime_error("cannot read " + child->name() + "'s genome file");
}

void checkCoalescenceLimit(const Genome *src, const Genome *tgt, const Genome *limit) {
    if (!limit) return;
    const Genome *mrca = lowestCommonAncestor(src, tgt);
    for (const Genome *g = mrca; g; g = g->parent())
        if (g == limit) return;
    throw runtime_error("the coalescence limit, " + limit->name() + ", is not " + mrca->name() +
                        " (the lowest common ancestor of " + src->name() + " and " + tgt->name() + ") or above it");
}

namespace {

/* Pieces at one genome, each pair of bases once: those on one diagonal (same target
 * sequence, strand and source-target offset) that overlap are merged. */
void dedupe(vector<LiftPiece> &v) {
    auto diag = [](const LiftPiece &p) { return p.reversed ? p.tgtStart + p.srcStart + p.length : p.tgtStart - p.srcStart; };
    sort(v.begin(), v.end(), [&](const LiftPiece &a, const LiftPiece &b) {
        if (a.tgtSeq != b.tgtSeq) return a.tgtSeq < b.tgtSeq;
        if (a.reversed != b.reversed) return b.reversed;
        int64_t da = diag(a), db = diag(b);
        if (da != db) return da < db;
        if (a.srcStart != b.srcStart) return a.srcStart < b.srcStart;
        return a.length < b.length;
    });
    size_t n = 0;
    for (size_t i = 0; i < v.size(); i++) {
        if (n > 0) {
            LiftPiece &p = v[n - 1];
            const LiftPiece &q = v[i];
            if (p.tgtSeq == q.tgtSeq && p.reversed == q.reversed && diag(p) == diag(q) && q.srcStart < p.srcStart + p.length) {
                int64_t d = diag(p), end = max(p.srcStart + p.length, q.srcStart + q.length);
                p.length = end - p.srcStart;
                p.tgtStart = p.reversed ? d - p.srcStart - p.length : d + p.srcStart;
                continue;
            }
        }
        v[n++] = v[i];
    }
    v.resize(n);
}

/* HAL's mapRecursiveParalogies: cur, at mrca, gains the paralogs that coalesce with it
 * at or below limit (see liftInterval). */
void addParalogs(const Genome *mrca, const Genome *limit, vector<LiftPiece> &cur, CursorCache &cursors) {
    vector<const Genome *> path;   /* mrca and the genomes above it, up to the limit's child */
    for (const Genome *g = mrca; g != limit; g = g->parent()) path.push_back(g);
    vector<LiftPiece> result, level = cur, up, unmapped, copies, next;
    for (size_t i = 0; i < path.size() && !level.empty(); i++) {
        const Genome *g = path[i];
        liftUpBranch(g, level, up, &unmapped, cursors);
        liftDownBranch(g, true, up, copies, cursors);   /* mapSelf: every copy in g, these included */
        copies.insert(copies.end(), unmapped.begin(), unmapped.end());
        for (size_t j = i; j-- > 0 && !copies.empty();) {
            liftDownBranch(path[j], false, copies, next, cursors);
            copies.swap(next);
        }
        result.insert(result.end(), copies.begin(), copies.end());
        level.swap(up);
    }
    dedupe(result);
    cur.swap(result);
}
}

void liftInterval(const Genome *src, uint32_t srcSeq, int64_t start, int64_t end, const Genome *tgt, bool dupes,
                  vector<LiftPiece> &out, CursorCache *cursors, const Genome *coalescenceLimit) {
    out.clear();
    unique_ptr<CursorCache> own;
    if (!cursors) {
        own.reset(new CursorCache());
        cursors = own.get();
    }
    if (!dupes) coalescenceLimit = nullptr;   /* as HAL: the limit is for paralogs */
    checkCoalescenceLimit(src, tgt, coalescenceLimit);
    if (end <= start) return;
    const Genome *mrca = lowestCommonAncestor(src, tgt);
    vector<LiftPiece> cur{LiftPiece{start, srcSeq, start, end - start, false}}, next;
    for (const Genome *g = src; g != mrca && !cur.empty(); g = g->parent()) {
        liftUpBranch(g, cur, next, nullptr, *cursors);
        cur.swap(next);
    }
    if (coalescenceLimit && coalescenceLimit != mrca && !cur.empty()) addParalogs(mrca, coalescenceLimit, cur, *cursors);
    vector<const Genome *> down;
    for (const Genome *g = tgt; g != mrca; g = g->parent()) down.push_back(g);
    for (auto it = down.rbegin(); it != down.rend() && !cur.empty(); ++it) {
        liftDownBranch(*it, dupes, cur, next, *cursors);
        cur.swap(next);
    }
    out.swap(cur);
}

/* ---------------------------------------------------------------- mapped blocks, as HAL's BlockMapper
 *
 * This follows HAL's code closely -- api/impl/halMappedSegment.cpp and
 * halSegmentMapper.cpp for the order, the merge test and insertAndBreakOverlaps;
 * liftover/impl/halBlockMapper.cpp for BlockMapper::extractSegment -- because hal
 * liftover's output is to be byte-identical to halLiftover's and blockViz's blocks
 * the same as HAL's.  Where it differs in form (pieces instead of segment iterators),
 * the comments say which HAL code it stands for. */

bool mappedSegLess(const MappedSeg &a, const MappedSeg &b) {
    if (a.tLo != b.tLo) return a.tLo < b.tLo;
    if (a.tHi != b.tHi) return a.tHi < b.tHi;
    if (a.sLo != b.sLo) return a.sLo < b.sLo;
    return a.sHi < b.sHi;
}

namespace {

/* The part of m on target [lo, hi] (inclusive), source cut to match. */
MappedSeg clipTarget(const MappedSeg &m, int64_t lo, int64_t hi) {
    MappedSeg r = m;
    r.tLo = lo;
    r.tHi = hi;
    if (m.parallel()) {
        r.sLo = m.sLo + (lo - m.tLo);
        r.sHi = m.sHi - (m.tHi - hi);
    } else {
        r.sLo = m.sLo + (m.tHi - hi);
        r.sHi = m.sHi - (lo - m.tLo);
    }
    return r;
}

/* insertAndBreakOverlaps over the whole set: cut each segment at every boundary of
 * any segment overlapping it on the target, so that overlapping segments become
 * identical on the target; then keep one of each (source, target) pair, ordered. */
vector<MappedSeg> breakOverlaps(vector<MappedSeg> segs) {
    vector<MappedSeg> out;
    sort(segs.begin(), segs.end(), [](const MappedSeg &a, const MappedSeg &b) { return a.tLo < b.tLo; });
    size_t i = 0;
    while (i < segs.size()) {
        /* a cluster of segments connected by target overlap */
        size_t j = i + 1;
        int64_t hi = segs[i].tHi;
        while (j < segs.size() && segs[j].tLo <= hi) hi = max(hi, segs[j++].tHi);
        if (j == i + 1) {
            out.push_back(segs[i]);
        } else {
            vector<int64_t> cuts;     /* first positions of pieces */
            for (size_t k = i; k < j; k++) {
                cuts.push_back(segs[k].tLo);
                cuts.push_back(segs[k].tHi + 1);
            }
            sort(cuts.begin(), cuts.end());
            cuts.erase(unique(cuts.begin(), cuts.end()), cuts.end());
            for (size_t k = i; k < j; k++) {
                const MappedSeg &m = segs[k];
                auto c = upper_bound(cuts.begin(), cuts.end(), m.tLo);
                int64_t from = m.tLo;
                for (; c != cuts.end() && *c <= m.tHi; ++c) {
                    out.push_back(clipTarget(m, from, *c - 1));
                    from = *c;
                }
                out.push_back(clipTarget(m, from, m.tHi));
            }
        }
        i = j;
    }
    sort(out.begin(), out.end(), mappedSegLess);
    out.erase(unique(out.begin(), out.end(),
                     [](const MappedSeg &a, const MappedSeg &b) { return !mappedSegLess(a, b) && !mappedSegLess(b, a); }),
              out.end());
    return out;
}

/* MappedSegment::canMergeRightWith(next, cutSet, sourceCutSet), sourceCutSet null for
 * none */
bool canMergeRight(const MappedSeg &a, const MappedSeg &b, const set<int64_t> &cutSet, const set<int64_t> *sourceCutSet) {
    if (a.tRev != b.tRev || a.sRev != b.sRev) return false;
    int64_t qdelta, rdelta, cut, sourceCut;
    if (!a.tRev && !a.sRev) {
        qdelta = b.tStart() - a.tEnd();
        rdelta = b.sStart() - a.sEnd();
        cut = a.tEnd();
        sourceCut = a.sEnd();
    } else if (a.tRev && a.sRev) {
        qdelta = b.tEnd() - a.tStart();
        rdelta = b.sEnd() - a.sStart();
        cut = a.tStart();
        sourceCut = a.sStart();
    } else if (!a.tRev && a.sRev) {
        qdelta = b.tStart() - a.tEnd();
        rdelta = a.sEnd() - b.sStart();
        cut = a.tEnd();
        sourceCut = b.sStart();
    } else {
        qdelta = b.tEnd() - a.tStart();
        rdelta = a.sStart() - b.sEnd();
        cut = a.tStart();
        sourceCut = b.sEnd();
    }
    if (qdelta != 1 || rdelta != 1) return false;
    if (sourceCutSet && sourceCutSet->count(sourceCut)) return false;
    return cutSet.find(cut) == cutSet.end();
}

/* BlockMapper::equalTargetStart */
bool equalTargetStart(const MappedSeg &a, const MappedSeg &b) { return a.tLo == b.tLo; }
}

vector<MappedSeg> mappedSegments(const Genome *src, uint32_t srcSeq, int64_t start, int64_t end, const Genome *tgt, bool dupes,
                                 const Genome *coalescenceLimit, CursorCache &cursors, bool flip) {
    vector<LiftPiece> pieces;
    liftInterval(src, srcSeq, start, end, tgt, dupes, pieces, &cursors, coalescenceLimit);
    int64_t srcOff = src->sequenceStart(srcSeq);
    vector<MappedSeg> segs;
    segs.reserve(pieces.size());
    for (const LiftPiece &p : pieces) {
        int64_t tOff = tgt->sequenceStart(p.tgtSeq);
        segs.push_back(MappedSeg{tOff + p.tgtStart, tOff + p.tgtStart + p.length - 1, p.reversed != flip,
                                 srcOff + p.srcStart, srcOff + p.srcStart + p.length - 1, flip, p.tgtSeq});
    }
    return breakOverlaps(move(segs));
}

void extractBlocks(const vector<MappedSeg> &segs, const function<void(const vector<size_t> &)> &emit,
                   const vector<bool> *paralogous, const set<int64_t> *sourceCuts) {
    vector<bool> gone(segs.size(), false);
    set<int64_t> queryCutPoints;
    vector<size_t> fragments;
    for (size_t start = 0; start < segs.size(); start++) {
        if (gone[start]) continue;
        fragments.assign(1, start);
        uint32_t startSeq = segs[start].tSeq;
        auto nextAlive = [&](size_t k) {
            while (k < segs.size() && gone[k]) k++;
            return k;
        };
        vector<size_t> v1{start}, v2, toErase;
        size_t next = nextAlive(start + 1);
        while (next < segs.size() && equalTargetStart(segs[v1.back()], segs[next])) {
            v1.push_back(next);
            next = nextAlive(next + 1);
        }
        while (next < segs.size()) {
            while (next < segs.size() && (v2.empty() || equalTargetStart(segs[v2.back()], segs[next])) &&
                   v2.size() < v1.size()) {
                v2.push_back(next);
                next = nextAlive(next + 1);
            }
            bool canMerge = v1.size() == v2.size();
            for (size_t i = 0; i < v1.size() && canMerge; ++i)
                canMerge = segs[v2[i]].tSeq == startSeq && canMergeRight(segs[v1[i]], segs[v2[i]], queryCutPoints, sourceCuts) &&
                           (!paralogous || (*paralogous)[v1[i]] == (*paralogous)[v2[i]]);
            if (!canMerge) break;
            fragments.push_back(v2[0]);
            toErase.push_back(v2[0]);
            v1.clear();
            swap(v1, v2);
        }
        if (v1.size() > 1) {
            const MappedSeg &b = segs[fragments.back()];
            queryCutPoints.insert(max(b.tStart(), b.tEnd()));
        }
        for (size_t e : toErase) gone[e] = true;
        emit(fragments);
    }
}

LiftBlock liftBlockOf(const vector<MappedSeg> &segs, const vector<size_t> &fragments, const Genome *src, uint32_t srcSeq,
                      const Genome *tgt) {
    const MappedSeg &front = segs[fragments.front()], &back = segs[fragments.back()];
    int64_t tLo = min(front.tLo, back.tLo), tHi = max(front.tHi, back.tHi);
    int64_t sLo = min(front.sLo, back.sLo), sHi = max(front.sHi, back.sHi);
    if (tHi - tLo != sHi - sLo) throw runtime_error("liftover: a mapped block is not ungapped (internal error)");
    return LiftBlock{sLo - src->sequenceStart(srcSeq), front.tSeq, tLo - tgt->sequenceStart(front.tSeq), sHi - sLo + 1,
                     !front.parallel()};
}

void liftBlocks(const Genome *src, uint32_t srcSeq, int64_t start, int64_t end, const Genome *tgt, bool dupes,
                const Genome *coalescenceLimit, CursorCache &cursors, vector<LiftBlock> &out) {
    vector<MappedSeg> segs = mappedSegments(src, srcSeq, start, end, tgt, dupes, coalescenceLimit, cursors, false);
    extractBlocks(segs, [&](const vector<size_t> &fragments) { out.push_back(liftBlockOf(segs, fragments, src, srcSeq, tgt)); });
}
}
