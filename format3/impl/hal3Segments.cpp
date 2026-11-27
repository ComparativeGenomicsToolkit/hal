/*
 * HAL format 3: a genome's branches as HAL's segments.  See hal3Segments.h.
 */
#include "hal3Segments.h"
#include "hal3Liftover.h"

#include <algorithm>
#include <stdexcept>

using namespace std;

namespace hal3 {

void branchSegments(const Genome *p, BottomSegments &bottoms, vector<TopSegments> &tops) {
    const vector<const Genome *> &children = p->children();
    if (children.empty()) throw runtime_error(p->name() + " has no children");
    bottoms = BottomSegments();
    tops.assign(children.size(), TopSegments());

    /* every child's runs, by child sequence (in child order, as forEachRun gives them) */
    vector<vector<vector<lmap_hit>>> runs(children.size());
    vector<int64_t> points;
    for (uint32_t i = 0; i < p->numSequences(); i++) {
        points.push_back(p->sequenceStart(i));
        points.push_back(p->sequenceStart(i) + p->sequenceLength(i));
    }
    for (size_t c = 0; c < children.size(); c++) {
        const Genome *ch = children[c];
        runs[c].resize(ch->numSequences());
        for (uint32_t j = 0; j < ch->numSequences(); j++)
            forEachRun(ch, j, [&](const lmap_hit &h) {
                if (h.b_member >= p->numSequences()) throw runtime_error(ch->name() + ": a run on no sequence of " + p->name());
                runs[c][j].push_back(h);
                const int64_t ps = p->sequenceStart(h.b_member) + h.b;
                points.push_back(ps);
                points.push_back(ps + h.len);
            });
    }
    sort(points.begin(), points.end());
    points.erase(unique(points.begin(), points.end()), points.end());

    /* the bottom segments: between consecutive breakpoints, sequence by sequence */
    for (uint32_t i = 0; i < p->numSequences(); i++) {
        const int64_t s = p->sequenceStart(i), e = s + p->sequenceLength(i);
        uint64_t n = 0;
        for (auto it = lower_bound(points.begin(), points.end(), s); it != points.end() && *it < e; ++it, n++) {
            bottoms.start.push_back(*it);
            bottoms.length.push_back(*(it + 1) - *it);   /* e is a breakpoint, so it + 1 exists */
        }
        bottoms.perSequence.push_back(n);
    }
    const size_t nb = bottoms.size();
    auto bottomAt = [&](int64_t x) { return (int64_t)(lower_bound(bottoms.start.begin(), bottoms.start.end(), x) - bottoms.start.begin()); };

    bottoms.child.assign(children.size(), vector<int64_t>(nb, -1));
    bottoms.childReversed.assign(children.size(), vector<uint8_t>(nb, 0));
    for (size_t c = 0; c < children.size(); c++) {
        const Genome *ch = children[c];
        TopSegments &t = tops[c];
        auto add = [&](int64_t start, int64_t len, int64_t parent, bool rev) {
            t.start.push_back(start);
            t.length.push_back(len);
            t.parent.push_back(parent);
            t.reversed.push_back(rev ? 1 : 0);
            t.nextParalogy.push_back(-1);
        };
        for (uint32_t j = 0; j < ch->numSequences(); j++) {
            const int64_t off = ch->sequenceStart(j), len = ch->sequenceLength(j);
            const size_t before = t.size();
            int64_t pos = 0;
            for (const lmap_hit &h : runs[c][j]) {
                if (h.a < pos) throw runtime_error(ch->name() + ": runs overlap on " + ch->sequenceName(j));
                if (h.a > pos) add(off + pos, h.a - pos, -1, false);
                /* the run, cut at the breakpoints inside its parent interval: pieces in
                 * child order (the parent's reverse order on the reverse strand) */
                const int64_t ps = p->sequenceStart(h.b_member) + h.b, pe = ps + h.len;
                const auto lo = upper_bound(points.begin(), points.end(), ps), hi = lower_bound(points.begin(), points.end(), pe);
                vector<int64_t> cuts{ps};
                cuts.insert(cuts.end(), lo, hi);
                cuts.push_back(pe);
                const size_t np = cuts.size() - 1;
                for (size_t k = 0; k < np; k++) {
                    const size_t q = h.strand ? np - 1 - k : k;   /* the parent piece [cuts[q], cuts[q+1]) */
                    const int64_t plen = cuts[q + 1] - cuts[q];
                    const int64_t a = h.strand ? h.a + (pe - cuts[q + 1]) : h.a + (cuts[q] - ps);
                    add(off + a, plen, bottomAt(cuts[q]), h.strand != 0);
                }
                pos = h.a + h.len;
            }
            if (pos < len) add(off + pos, len - pos, -1, false);
            t.perSequence.push_back(t.size() - before);
        }
        /* copies on one bottom segment: a ring in child order, the first canonical */
        vector<int64_t> first(nb, -1), last(nb, -1);
        for (size_t k = 0; k < t.size(); k++) {
            const int64_t b = t.parent[k];
            if (b < 0) continue;
            if (first[(size_t)b] < 0) {
                first[(size_t)b] = (int64_t)k;
                bottoms.child[c][(size_t)b] = (int64_t)k;
                bottoms.childReversed[c][(size_t)b] = t.reversed[k];
            } else {
                t.nextParalogy[(size_t)last[(size_t)b]] = (int64_t)k;
            }
            last[(size_t)b] = (int64_t)k;
        }
        for (size_t b = 0; b < nb; b++)
            if (first[b] >= 0 && first[b] != last[b]) t.nextParalogy[(size_t)last[b]] = first[b];
    }
}
}
