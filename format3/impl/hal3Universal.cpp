/*
 * HAL format 3: the universal column axis.  See hal3Universal.h.
 */
#include "hal3Universal.h"
#include "hal3Walk.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdlib>
#include <memory>
#include <new>
#include <stdexcept>
#include <sys/mman.h>
#ifdef __GLIBC__
#include <malloc.h>
#endif

using namespace std;

namespace hal3 {

bool placementLess(const Placement &x, const Placement &y) {
    if (x.slot != y.slot) return x.slot < y.slot;
    if (x.right() != y.right()) return !x.right();
    int gx = x.genome(), gy = y.genome();
    if (gx != gy) return x.right() ? gx < gy : gx > gy;
    return x.right() ? x.jcode < y.jcode : x.jcode > y.jcode;
}

void Moments::add(int64_t a, int64_t b) {
    if (a >= b) return;
    /* sums over 0 .. m-1, exact in 128 bits (m < 2^40 here), then taken mod 2^64 */
    auto sum1 = [](unsigned __int128 m) { return m * (m - 1) / 2; };
    auto sum2 = [](unsigned __int128 m) { return m == 0 ? m : (m - 1) * m * (2 * m - 1) / 6; };
    n += (uint64_t)(b - a);
    s1 += (uint64_t)(sum1((uint64_t)b) - sum1((uint64_t)a));
    s2 += (uint64_t)(sum2((uint64_t)b) - sum2((uint64_t)a));
}

void forEachTopInterval(const Genome *g, uint32_t seq, bool canonicalOnly, CursorCache &cursors,
                        const function<void(int64_t, int64_t)> &emit) {
    const int64_t len = g->sequenceLength(seq);
    int64_t s = 0, e = 0;   /* the interval being grown, [s, e); none while s == e */
    auto add = [&](int64_t a, int64_t b) {
        if (a >= b) return;
        if (a != e) {
            if (e > s) emit(s, e);
            s = a;
        }
        e = b;
    };
    if (!canonicalOnly) {
        /* the gaps between the branch's runs (which never overlap on this side): one
         * streaming pass over them, nothing kept */
        unique_ptr<lmap_cursor, void (*)(lmap_cursor *)> c(lmap_cursor_open(g->hgn(), 0, seq, nullptr, 0, 0),
                                                            lmap_cursor_close);
        if (!c) throw runtime_error("cannot open a cursor on " + g->name());
        lmap_hit h;
        int64_t pos = 0;
        int rc = lmap_cursor_seek(c.get(), 0, len);
        while (rc == 0 && (rc = lmap_cursor_next(c.get(), &h)) == 1) {
            rc = 0;
            add(pos, h.a);
            pos = max(pos, h.a + h.len);
        }
        if (rc != 0) throw runtime_error("cannot read the branch above " + g->name());
        add(pos, len);
    } else {
        /* what the canonical-only lift up leaves behind, a window at a time */
        const int64_t WINDOW = (int64_t)4 << 20;
        vector<LiftPiece> in(1), up, left;
        for (int64_t w = 0; w < len; w += WINDOW) {
            in[0] = LiftPiece{w, seq, w, min(len, w + WINDOW) - w, false};
            liftUpBranch(g, in, up, &left, cursors, true);
            sort(left.begin(), left.end(), [](const LiftPiece &x, const LiftPiece &y) { return x.tgtStart < y.tgtStart; });
            for (const LiftPiece &p : left) add(p.tgtStart, p.tgtStart + p.length);
        }
    }
    if (e > s) emit(s, e);
}

/* ---------------------------------------------------------------- the index */

namespace {

/* A block of 1 MB or more mapped by itself, smaller ones from the heap: a mapped block's
 * pages go back as soon as it is freed, and its unfilled end never takes any.  So the
 * index does not take twice its size while it is gathered, with no trimming of the heap
 * (which, with many threads, costs more than the gather).  A block that cannot be mapped
 * (a process's mappings are limited: vm.max_map_count, often 65530) comes from the heap
 * too; a header before the data says which. */
template <class T> struct BlockAlloc {
    typedef T value_type;
    static const size_t MAP_MIN = (size_t)1 << 20, HEAD = 16;
    static_assert(alignof(T) <= HEAD, "BlockAlloc: the header keeps T's alignment");
    BlockAlloc() = default;
    template <class U> BlockAlloc(const BlockAlloc<U> &) {}
    T *allocate(size_t n) {
        const size_t bytes = n * sizeof(T) + HEAD;
        char *p = nullptr;
        if (bytes >= MAP_MIN) {
            void *m = mmap(nullptr, bytes, PROT_READ | PROT_WRITE, MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
            if (m != MAP_FAILED) {
                p = (char *)m;
                p[0] = 1;
            }
        }
        if (!p) {
            if (!(p = (char *)malloc(bytes))) throw bad_alloc();
            p[0] = 0;
        }
        return (T *)(p + HEAD);
    }
    void deallocate(T *t, size_t n) {
        char *p = (char *)t - HEAD;
        if (p[0])
            munmap(p, n * sizeof(T) + HEAD);
        else
            free(p);
    }
    template <class U> bool operator==(const BlockAlloc<U> &) const { return true; }
    template <class U> bool operator!=(const BlockAlloc<U> &) const { return false; }
};
typedef vector<Placement, BlockAlloc<Placement>> Block;

/* Placements appended in blocks that double up to 256k entries (6 MB): no vector's slack
 * of up to 2x while the index is built, and freed block by block as it is gathered. */
class Blocks {
  public:
    void push(const Placement &p) {
        if (_blocks.empty() || _blocks.back().size() == _blocks.back().capacity()) {
            size_t cap = _blocks.empty() ? 64 : min<size_t>(2 * _blocks.back().capacity(), (size_t)1 << 18);
            _blocks.emplace_back();
            _blocks.back().reserve(cap);
        }
        _blocks.back().push_back(p);
        _size++;
    }
    size_t size() const { return _size; }
    vector<Block> &blocks() { return _blocks; }

  private:
    vector<Block> _blocks;
    size_t _size = 0;
};
}

UniversalIndex::UniversalIndex(const Alignment &aln, const Genome *backbone, bool leafInsertions, bool dupes,
                               const set<const Genome *> &excluded, bool allTops, int threads) {
    /* the scope, in the Newick's preorder (any genome it does not name after, as found) */
    set<const Genome *> scope;
    vector<const Genome *> found;
    for (vector<const Genome *> st{backbone}; !st.empty();) {
        const Genome *g = st.back();
        st.pop_back();
        scope.insert(g);
        found.push_back(g);
        for (auto c = g->children().rbegin(); c != g->children().rend(); ++c) st.push_back(*c);
    }
    auto enroll = [&](const Genome *g) {
        if (!scope.count(g) || _rank.count(g)) return;
        _rank[g] = (int)_genomes.size();
        _genomes.push_back(g);
    };
    for (const NewickNode &n : parseNewick(aln.manifest().newick)) {
        const Genome *g = aln.genome(n.name);
        if (g) enroll(g);
    }
    for (const Genome *g : found) enroll(g);
    if (_genomes[0] != backbone) throw runtime_error("internal error: the backbone is not first in preorder");
    /* the branches the lift reads through, held before anything opens them: those of the
     * genomes with tasks below (and so of their ancestors below the backbone) */
    const auto hold0 = chrono::steady_clock::now();
    vector<const Genome *> read;
    for (size_t r = 1; r < _genomes.size(); r++) {
        const Genome *g = _genomes[r];
        if (!excluded.count(g) && (allTops || leafInsertions || !g->children().empty())) read.push_back(g);
    }
    aln.holdGenomeFiles(read, threads);
    _holdSeconds = chrono::duration<double>(chrono::steady_clock::now() - hold0).count();
    const size_t ng = _genomes.size();
    if (ng >= ((size_t)1 << 22)) throw runtime_error("too many genomes for --universal");
    _covered.assign(ng, 0);
    _codeStart.resize(ng);
    _anchored.resize(ng);
    _topIntervals.assign(ng, 0);
    _topBases.resize(ng);
    _allBases.resize(ng);
    for (size_t r = 0; r < ng; r++) {
        const Genome *g = _genomes[r];
        _covered[r] = r > 0 && !excluded.count(g) && (leafInsertions || !g->children().empty());
        for (uint32_t q = 0; q < g->numSequences(); q++) _codeStart[r].push_back(g->sequenceStart(q) + q);
        int64_t total = g->numSequences() ? g->sequenceStart(g->numSequences() - 1) + g->sequenceLength(g->numSequences() - 1) : 0;
        _allBases[r].add(0, total);
    }
    _topBases[0] = _allBases[0];
    _topIntervals[0] = backbone->numSequences();

    /* tasks: runs of whole sequences of about 20 Mb */
    struct Task {
        int g;
        uint32_t q0, q1;
    };
    vector<Task> tasks;
    for (size_t r = 1; r < ng; r++) {
        if (!_covered[r] && !(allTops && !excluded.count(_genomes[r]))) continue;
        const Genome *g = _genomes[r];
        int64_t acc = 0;
        uint32_t q0 = 0;
        for (uint32_t q = 0; q < g->numSequences(); q++) {
            acc += g->sequenceLength(q);
            if (acc >= 20000000 || q + 1 == g->numSequences()) {
                tasks.push_back(Task{(int)r, q0, q + 1});
                q0 = q + 1;
                acc = 0;
            }
        }
    }
    const int nt = max(1, threads);
    struct Worker {
        unique_ptr<CursorCache> cursors;
        vector<Blocks> anchored;
        vector<Placement> flankless;
        vector<uint64_t> intervals;
        vector<Moments> bases;
    };
    vector<Worker> workers((size_t)nt);
    const auto lift0 = chrono::steady_clock::now();
    parallelEach(
        tasks.size(), nt,
        [&](size_t k, int w) {
            Worker &W = workers[(size_t)w];
            if (!W.cursors) {
                W.cursors.reset(new CursorCache((size_t)1 << 20, 256));
                W.anchored.resize(ng);
                W.intervals.assign(ng, 0);
                W.bases.resize(ng);
            }
            const Task &t = tasks[k];
            const Genome *G = _genomes[(size_t)t.g];
            const bool cov = _covered[(size_t)t.g] != 0;
            struct J {
                int64_t jcode, len;
                bool rightFlank;   /* placed by R (before it), not by L (after it) */
            };
            vector<J> js;
            vector<LiftPiece> cur, next, left;
            for (uint32_t q = t.q0; q < t.q1; q++) {
                const int64_t len = G->sequenceLength(q), gs = G->sequenceStart(q);
                forEachTopInterval(G, q, !dupes, *W.cursors, [&](int64_t s, int64_t e) {
                    W.intervals[(size_t)t.g]++;
                    W.bases[(size_t)t.g].add(gs + s, gs + e);
                    if (!cov) return;
                    if (s > 0 || e < len) {
                        cur.push_back(LiftPiece{(int64_t)js.size(), q, s > 0 ? s - 1 : e, 1, false});
                        js.push_back(J{code(t.g, q, s), e - s, s == 0});
                    } else {
                        W.flankless.push_back(Placement{-1, code(t.g, q, 0), Placement::pack(len, t.g, false, false)});
                    }
                });
            }
            /* each flank up to its top base K, in A: the slot next to K, as the table in
             * hal3Universal.h's order describes -- after L in G's direction, or before R */
            for (const Genome *a = G; !cur.empty(); a = a->parent()) {
                const int ar = rank(a);
                auto place = [&](const LiftPiece &p) {
                    const J &j = js[(size_t)p.srcStart];
                    const bool rev = p.reversed;
                    const int64_t k = j.rightFlank ? (rev ? p.tgtStart + 1 : p.tgtStart) : (rev ? p.tgtStart : p.tgtStart + 1);
                    W.anchored[(size_t)ar].push(
                        Placement{code(ar, p.tgtSeq, k), j.jcode, Placement::pack(j.len, t.g, rev, rev != j.rightFlank)});
                };
                if (a == backbone) {
                    for (const LiftPiece &p : cur) place(p);
                    break;
                }
                sort(cur.begin(), cur.end(), [](const LiftPiece &x, const LiftPiece &y) {
                    return x.tgtSeq != y.tgtSeq ? x.tgtSeq < y.tgtSeq : x.tgtStart < y.tgtStart;
                });
                liftUpBranch(a, cur, next, &left, *W.cursors, !dupes);
                if (a == G && !left.empty())
                    throw runtime_error("internal error: a flank of a top interval of " + G->name() + " has no parent");
                for (const LiftPiece &p : left) place(p);
                cur.swap(next);
            }
        });
    _liftSeconds = chrono::duration<double>(chrono::steady_clock::now() - lift0).count();

    /* Gather and sort, on the threads, freeing the blocks as they go.  A genome with many
     * placements is cut into buckets of keys as it is gathered (splitters from a sample of
     * it), and its buckets are sorted with the other genomes, largest first.  placementLess
     * is a total order, so the result is the same for any number of threads. */
    const auto sort0 = chrono::steady_clock::now();
    vector<vector<Block *>> blocksOf(ng);   /* per genome, its blocks in worker order */
    vector<size_t> placed(ng, 0);
    for (size_t r = 0; r < ng; r++)
        for (Worker &W : workers)
            if (W.cursors) {
                for (Block &b : W.anchored[r].blocks()) blocksOf[r].push_back(&b);
                placed[r] += W.anchored[r].size();
            }
    struct Big {
        size_t r;
        vector<Placement> splitters;
        vector<pair<size_t, size_t>> groups;   /* [first, last) of blocksOf[r] */
        vector<vector<size_t>> at;             /* per group, per bucket: its count, then where it goes */
        vector<size_t> bucketStart;            /* per bucket, and the end */
        size_t bucket(const Placement &p) const {
            return (size_t)(upper_bound(splitters.begin(), splitters.end(), p, placementLess) - splitters.begin());
        }
    };
    vector<Big> bigs;
    size_t bucketMin = (size_t)1 << 20;   /* HAL3_SORT_BUCKET_MIN: lower, for tests */
    if (const char *e = getenv("HAL3_SORT_BUCKET_MIN"))
        if (atoll(e) > 0) bucketMin = (size_t)atoll(e);
    for (size_t r = 0; r < ng; r++) {
        const size_t n = placed[r];
        if (nt == 1 || n < bucketMin) continue;
        Big B;
        B.r = r;
        const size_t nb = min((size_t)4 * nt, max((size_t)2, n >> 18));
        /* splitters: a sample of 64 a bucket, evenly spaced */
        const size_t ns = min(n, nb * 64);
        vector<Placement> sample;
        sample.reserve(ns);
        size_t i = 0, off = 0;
        for (Block *b : blocksOf[r]) {
            while (i < ns) {
                const size_t want = (size_t)((unsigned __int128)i * n / ns);
                if (want >= off + b->size()) break;
                sample.push_back((*b)[want - off]);
                i++;
            }
            off += b->size();
        }
        sort(sample.begin(), sample.end(), placementLess);
        for (size_t j = 1; j < nb; j++) B.splitters.push_back(sample[j * ns / nb]);
        /* groups of blocks of about n / (4 threads) placements */
        const size_t target = max((size_t)1, n / (4 * (size_t)nt));
        size_t first = 0, acc = 0;
        for (size_t k = 0; k < blocksOf[r].size(); k++) {
            acc += blocksOf[r][k]->size();
            if (acc >= target || k + 1 == blocksOf[r].size()) {
                B.groups.emplace_back(first, k + 1);
                first = k + 1;
                acc = 0;
            }
        }
        B.at.assign(B.groups.size(), vector<size_t>(nb, 0));
        bigs.push_back(move(B));
    }
    vector<pair<size_t, size_t>> groupTasks;   /* (big, group) */
    for (size_t x = 0; x < bigs.size(); x++)
        for (size_t g = 0; g < bigs[x].groups.size(); g++) groupTasks.emplace_back(x, g);
    /* count each group's placements per bucket */
    parallelEach(groupTasks.size(), nt, [&](size_t k, int) {
        Big &B = bigs[groupTasks[k].first];
        const size_t g = groupTasks[k].second;
        vector<size_t> &c = B.at[g];
        for (size_t j = B.groups[g].first; j < B.groups[g].second; j++)
            for (const Placement &p : *blocksOf[B.r][j]) c[B.bucket(p)]++;
    });
    /* where each group's part of each bucket goes; the big genomes' vectors made */
    for (Big &B : bigs) {
        const size_t nb = B.splitters.size() + 1;
        size_t pos = 0;
        for (size_t b = 0; b < nb; b++) {
            B.bucketStart.push_back(pos);
            for (vector<size_t> &c : B.at) {
                const size_t n = c[b];
                c[b] = pos;
                pos += n;
            }
        }
        B.bucketStart.push_back(pos);
    }
    parallelEach(bigs.size(), nt, [&](size_t x, int) { _anchored[bigs[x].r].resize(placed[bigs[x].r]); });
    /* each group's placements to their buckets, its blocks freed */
    parallelEach(groupTasks.size(), nt, [&](size_t k, int) {
        Big &B = bigs[groupTasks[k].first];
        const size_t g = groupTasks[k].second;
        vector<size_t> &at = B.at[g];
        vector<Placement> &v = _anchored[B.r];
        for (size_t j = B.groups[g].first; j < B.groups[g].second; j++) {
            Block &blk = *blocksOf[B.r][j];
            for (const Placement &p : blk) v[at[B.bucket(p)]++] = p;
            Block().swap(blk);
        }
    });
    /* then the sorts: each big genome's buckets, and each other genome gathered and sorted */
    struct SortTask {
        size_t n, r, lo, hi;
        bool gather;
    };
    vector<SortTask> sorts;
    vector<char> isBig(ng, 0);
    for (const Big &B : bigs) {
        isBig[B.r] = 1;
        for (size_t b = 0; b + 1 < B.bucketStart.size(); b++)
            if (B.bucketStart[b + 1] > B.bucketStart[b])
                sorts.push_back(SortTask{B.bucketStart[b + 1] - B.bucketStart[b], B.r, B.bucketStart[b], B.bucketStart[b + 1], false});
    }
    for (size_t r = 0; r < ng; r++)
        if (!isBig[r] && placed[r] > 0) sorts.push_back(SortTask{placed[r], r, 0, placed[r], true});
    stable_sort(sorts.begin(), sorts.end(), [](const SortTask &x, const SortTask &y) { return x.n > y.n; });
    parallelEach(sorts.size(), nt, [&](size_t k, int) {
        const SortTask &t = sorts[k];
        vector<Placement> &v = _anchored[t.r];
        if (t.gather) {
            v.reserve(t.n);
            for (Block *b : blocksOf[t.r]) {
                v.insert(v.end(), b->begin(), b->end());
                Block().swap(*b);
            }
        }
        sort(v.begin() + (ptrdiff_t)t.lo, v.begin() + (ptrdiff_t)t.hi, placementLess);
    });
    for (Worker &W : workers) {
        if (!W.cursors) continue;
        _flankless.insert(_flankless.end(), W.flankless.begin(), W.flankless.end());
        for (size_t r = 1; r < ng; r++) {
            _topIntervals[r] += W.intervals[r];
            _topBases[r].add(W.bases[r]);
        }
    }
    workers.clear();
#ifdef __GLIBC__
    malloc_trim(0);   /* the small blocks' pages, once */
#endif
    sort(_flankless.begin(), _flankless.end(), [](const Placement &x, const Placement &y) {
        return x.genome() != y.genome() ? x.genome() < y.genome() : x.jcode < y.jcode;
    });
    _sortSeconds = chrono::duration<double>(chrono::steady_clock::now() - sort0).count();

    /* every covered interval placed once: counts and bases agree */
    uint64_t want = 0, bases = 0, placedBases = 0;
    for (size_t r = 1; r < ng; r++)
        if (_covered[r]) {
            want += _topIntervals[r];
            bases += _topBases[r].n;
        }
    _placements = _flankless.size();
    for (const Placement &p : _flankless) placedBases += (uint64_t)p.len();
    for (size_t r = 0; r < ng; r++) {
        _placements += _anchored[r].size();
        for (const Placement &p : _anchored[r]) placedBases += (uint64_t)p.len();
        if (!_anchored[r].empty() && _genomes[r]->children().empty())
            throw runtime_error("internal error: an interval anchored in leaf " + _genomes[r]->name());
    }
    if (_placements != want || placedBases != bases)
        throw runtime_error("internal error: " + to_string(_placements) + " intervals placed (" + to_string(placedBases) +
                            " bases) of " + to_string(want) + " (" + to_string(bases) + ")");
    _columns = (int64_t)(_allBases[0].n + bases);
}

int UniversalIndex::rank(const Genome *g) const {
    auto r = _rank.find(g);
    return r == _rank.end() ? -1 : r->second;
}

void UniversalIndex::decode(int rank, int64_t code, uint32_t &q, int64_t &k) const {
    const vector<int64_t> &cs = _codeStart[(size_t)rank];
    q = (uint32_t)(upper_bound(cs.begin(), cs.end(), code) - cs.begin() - 1);
    k = code - cs[q];
}

/* ---------------------------------------------------------------- the planner */

UniversalPlanner::UniversalPlanner(const UniversalIndex &index, const vector<TopRange> &backbone, bool whole, int64_t chunk)
    : _idx(index), _ranges(backbone), _whole(whole), _chunk(chunk) {
    if (whole)
        for (const Placement &p : index.flankless()) {
            uint32_t q;
            int64_t k;
            index.decode(p.genome(), p.jcode, q, k);
            _ranges.push_back(TopRange{p.genome(), q, 0, p.len()});
        }
}

/* The run [lo, hi) of genome g, with the placements anchored on its bases: slots lo .. hi,
 * less a slot-lo placement anchored on lo-1 and a slot-hi one anchored on hi. */
UniversalPlanner::Frame UniversalPlanner::frame(int g, int64_t lo, int64_t hi, bool rev, int depth) const {
    const vector<Placement> &a = _idx.anchoredIn(g);
    size_t b = (size_t)(lower_bound(a.begin(), a.end(), lo, [](const Placement &p, int64_t x) { return p.slot < x; }) - a.begin());
    size_t e = (size_t)(upper_bound(a.begin(), a.end(), hi, [](int64_t x, const Placement &p) { return x < p.slot; }) - a.begin());
    while (b < e && a[b].slot == lo && !a[b].right()) b++;
    while (e > b && a[e - 1].slot == hi && a[e - 1].right()) e--;
    return Frame{g, depth, rev, lo, hi, rev ? hi : lo, b, e, rev ? e : b};
}

/* Up to `want` more columns of the walk on stack st (to out, if given); returns how many.
 * A placement is entered as a frame of its own (visited counts them), laid out reversed
 * when its strand differs from the orientation of the run it hangs off. */
int64_t UniversalPlanner::step(vector<Frame> &st, int64_t want, vector<Segment> *out, uint64_t &visited, int &maxDepth) const {
    int64_t cols = 0;
    while (cols < want && !st.empty()) {
        Frame &f = st.back();
        const vector<Placement> &a = _idx.anchoredIn(f.g);
        const Placement *p = nullptr;
        if (!f.rev) {
            if (f.it < f.e && a[f.it].slot == f.cur) p = &a[f.it++];
        } else if (f.it > f.b && a[f.it - 1].slot == f.cur) {
            p = &a[--f.it];
        }
        if (p) {
            const int d = f.depth + 1;
            const bool r = p->rev() != f.rev;
            st.push_back(frame(p->genome(), p->jcode, p->jcode + p->len(), r, d));   /* f is invalid from here */
            visited++;
            maxDepth = max(maxDepth, d);
            continue;
        }
        if (f.cur == (f.rev ? f.lo : f.hi)) {
            st.pop_back();
            continue;
        }
        const int64_t next = !f.rev ? (f.it < f.e ? a[f.it].slot : f.hi) : (f.it > f.b ? a[f.it - 1].slot : f.lo);
        const int64_t k = min(f.rev ? f.cur - next : next - f.cur, want - cols);
        if (out) {
            uint32_t q;
            int64_t pos;
            _idx.decode(f.g, f.rev ? f.cur - k : f.cur, q, pos);
            out->push_back(Segment{cols, f.g, q, pos, k, f.rev, f.depth});
        }
        f.cur += f.rev ? -k : k;
        cols += k;
    }
    return cols;
}

void UniversalPlanner::run(int threads) {
    _chunks.clear();
    _snaps.clear();
    _u = 0;
    _visited = 0;
    _maxDepth = 0;
    const size_t nb = _ranges.size() - (_whole ? _idx.flankless().size() : 0);
    /* each range's chunks, counting its columns from 0; the largest ranges first */
    struct Part {
        vector<Chunk> chunks;
        vector<vector<Frame>> snaps;
        int64_t cols = 0;
        uint64_t visited = 0;
        int maxDepth = 0;
    };
    vector<Part> parts(_ranges.size());
    vector<size_t> order(_ranges.size());
    for (size_t r = 0; r < order.size(); r++) order[r] = r;
    stable_sort(order.begin(), order.end(),
                [&](size_t x, size_t y) { return _ranges[x].end - _ranges[x].start > _ranges[y].end - _ranges[y].start; });
    parallelEach(order.size(), threads, [&](size_t i, int) {
        const size_t r = order[i];
        const TopRange &t = _ranges[r];
        Part &p = parts[r];
        if (r >= nb) p.visited++;   /* a flankless interval */
        vector<Frame> st{frame(t.g, _idx.code(t.g, t.seq, t.start), _idx.code(t.g, t.seq, t.end), false, 0)};
        for (;;) {
            Chunk c{r, p.cols, 0, t.start + (st.empty() ? 0 : st[0].cur - st[0].lo)};
            vector<Frame> snap = st;
            c.cols = step(st, _chunk, nullptr, p.visited, p.maxDepth);
            if (c.cols == 0) break;
            p.chunks.push_back(c);
            p.snaps.push_back(move(snap));
            p.cols += c.cols;
        }
    });
    size_t n = 0;
    for (const Part &p : parts) n += p.chunks.size();
    _chunks.reserve(n);
    _snaps.reserve(n);
    for (Part &p : parts) {
        for (size_t j = 0; j < p.chunks.size(); j++) {
            p.chunks[j].u0 += _u;
            _chunks.push_back(p.chunks[j]);
            _snaps.push_back(move(p.snaps[j]));
        }
        _u += p.cols;
        _visited += p.visited;
        _maxDepth = max(_maxDepth, p.maxDepth);
        p = Part();
    }
    if (_whole && (_visited != _idx.placements() || _u != _idx.columns()))
        throw runtime_error("internal error: the universal axis visited " + to_string(_visited) + " of " +
                            to_string(_idx.placements()) + " intervals, " + to_string(_u) + " of " +
                            to_string(_idx.columns()) + " columns");
}

void UniversalPlanner::segments(size_t k, vector<Segment> &out) const {
    out.clear();
    vector<Frame> st = _snaps[k];
    uint64_t visited = 0;
    int depth = 0;
    if (step(st, _chunks[k].cols, &out, visited, depth) != _chunks[k].cols)
        throw runtime_error("internal error: chunk " + to_string(k) + " of the universal axis replays short");
}
}
