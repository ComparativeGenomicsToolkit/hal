/*
 * HAL format 3: liftover of BED files.  See hal3BedLiftover.h.
 *
 * This follows halLiftover's code closely -- liftover/impl/halLiftover.cpp,
 * halBlockLiftover.cpp and halBlockMapper.cpp (BlockMapper::extractSegment), and
 * api/impl/halMappedSegment.cpp / halSegmentMapper.cpp for the ordering, the merge
 * test and insertAndBreakOverlaps -- because the goal is byte-identical output.
 * Where it differs in form (pieces instead of segment iterators), the comments say
 * which HAL code it stands for.
 */
#include "hal3BedLiftover.h"

#include <algorithm>
#include <cassert>
#include <functional>
#include <limits>
#include <memory>
#include <stdexcept>

using namespace std;

namespace hal3 {

/* ---------------------------------------------------------------- halLiftover's output */

namespace {

/* A mapped segment, as halLiftover's MappedSegment: a target interval and a source
 * interval, each with an orientation, in genome coordinates (inclusive ends). */
struct MSeg {
    int64_t tLo, tHi;
    bool tRev;
    int64_t sLo, sHi;
    bool sRev;
    uint32_t tSeq;
    int64_t tStart() const { return tRev ? tHi : tLo; }   /* getStartPosition() */
    int64_t tEnd() const { return tRev ? tLo : tHi; }     /* getEndPosition() */
    int64_t sStart() const { return sRev ? sHi : sLo; }
    int64_t sEnd() const { return sRev ? sLo : sHi; }
    /* source and target run the same way, or opposite ways */
    bool parallel() const { return tRev == sRev; }
};

/* MappedSegment::lessThan (fastComp == slowComp): target (low, high), then source. */
bool msLess(const MSeg &a, const MSeg &b) {
    if (a.tLo != b.tLo) return a.tLo < b.tLo;
    if (a.tHi != b.tHi) return a.tHi < b.tHi;
    if (a.sLo != b.sLo) return a.sLo < b.sLo;
    return a.sHi < b.sHi;
}

/* The part of m on target [lo, hi] (inclusive), source cut to match. */
MSeg clipTarget(const MSeg &m, int64_t lo, int64_t hi) {
    MSeg r = m;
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
vector<MSeg> breakOverlaps(vector<MSeg> segs) {
    vector<MSeg> out;
    sort(segs.begin(), segs.end(), [](const MSeg &a, const MSeg &b) { return a.tLo < b.tLo; });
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
                const MSeg &m = segs[k];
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
    sort(out.begin(), out.end(), msLess);
    out.erase(unique(out.begin(), out.end(),
                     [](const MSeg &a, const MSeg &b) { return !msLess(a, b) && !msLess(b, a); }),
              out.end());
    return out;
}

/* MappedSegment::canMergeRightWith(next, cutSet = queryCutPoints, sourceCutSet = {}). */
bool canMergeRight(const MSeg &a, const MSeg &b, const set<int64_t> &cutSet) {
    if (a.tRev != b.tRev || a.sRev != b.sRev) return false;
    int64_t qdelta, rdelta, cut;
    if (!a.tRev && !a.sRev) {
        qdelta = b.tStart() - a.tEnd();
        rdelta = b.sStart() - a.sEnd();
        cut = a.tEnd();
    } else if (a.tRev && a.sRev) {
        qdelta = b.tEnd() - a.tStart();
        rdelta = b.sEnd() - a.sStart();
        cut = a.tStart();
    } else if (!a.tRev && a.sRev) {
        qdelta = b.tStart() - a.tEnd();
        rdelta = a.sEnd() - b.sStart();
        cut = a.tEnd();
    } else {
        qdelta = b.tEnd() - a.tStart();
        rdelta = a.sStart() - b.sEnd();
        cut = a.tStart();
    }
    if (qdelta != 1 || rdelta != 1) return false;
    return cutSet.find(cut) == cutSet.end();
}

/* BlockMapper::equalTargetStart */
bool equalTargetStart(const MSeg &a, const MSeg &b) { return a.tLo == b.tLo; }

/* liftInterval's pieces of [start, end) of source sequence srcSeq as halLiftover's
 * mapped segments (flip: as for a BED line on '-'), overlaps on the target broken */
vector<MSeg> mappedSegments(const Genome *src, uint32_t srcSeq, int64_t start, int64_t end, const Genome *tgt, bool dupes,
                            const Genome *coalescenceLimit, CursorCache &cursors, bool flip) {
    vector<LiftPiece> pieces;
    liftInterval(src, srcSeq, start, end, tgt, dupes, pieces, &cursors, coalescenceLimit);
    int64_t srcOff = src->sequenceStart(srcSeq);
    vector<MSeg> segs;
    segs.reserve(pieces.size());
    for (const LiftPiece &p : pieces) {
        int64_t tOff = tgt->sequenceStart(p.tgtSeq);
        segs.push_back(MSeg{tOff + p.tgtStart, tOff + p.tgtStart + p.length - 1, p.reversed != flip,
                            srcOff + p.srcStart, srcOff + p.srcStart + p.length - 1, flip, p.tgtSeq});
    }
    return breakOverlaps(move(segs));
}

/* The loop over _mappedSegments with BlockMapper::extractSegment: emit(fragments) for
 * each mapped block, fragments the indices in segs of its segments, first to last, each
 * continuing the one before it on both genomes (so all on one target sequence). */
void extractBlocks(const vector<MSeg> &segs, const function<void(const vector<size_t> &)> &emit) {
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
                canMerge = segs[v2[i]].tSeq == startSeq && canMergeRight(segs[v1[i]], segs[v2[i]], queryCutPoints);
            if (!canMerge) break;
            fragments.push_back(v2[0]);
            toErase.push_back(v2[0]);
            v1.clear();
            swap(v1, v2);
        }
        if (v1.size() > 1) {
            const MSeg &b = segs[fragments.back()];
            queryCutPoints.insert(max(b.tStart(), b.tEnd()));
        }
        for (size_t e : toErase) gone[e] = true;
        emit(fragments);
    }
}
}

void liftBlocks(const Genome *src, uint32_t srcSeq, int64_t start, int64_t end, const Genome *tgt, bool dupes,
                const Genome *coalescenceLimit, CursorCache &cursors, vector<LiftBlock> &out) {
    vector<MSeg> segs = mappedSegments(src, srcSeq, start, end, tgt, dupes, coalescenceLimit, cursors, false);
    int64_t srcOff = src->sequenceStart(srcSeq);
    extractBlocks(segs, [&](const vector<size_t> &fragments) {
        const MSeg &front = segs[fragments.front()], &back = segs[fragments.back()];
        int64_t tLo = min(front.tLo, back.tLo), tHi = max(front.tHi, back.tHi);
        int64_t sLo = min(front.sLo, back.sLo), sHi = max(front.sHi, back.sHi);
        if (tHi - tLo != sHi - sLo) throw runtime_error("liftover: a mapped block is not ungapped (internal error)");
        out.push_back(LiftBlock{sLo - srcOff, front.tSeq, tLo - tgt->sequenceStart(front.tSeq), sHi - sLo + 1, !front.parallel()});
    });
}

BedLiftover::BedLiftover(const Alignment &alignment, const Genome *src, const Genome *tgt, const BedLiftoverOptions &opts,
                         ostream *out)
    : _src(src), _tgt(tgt), _opts(opts), _out(out), _dna(alignment) {
    if (_opts.pslWithName) _opts.psl = true;
    checkCoalescenceLimit(src, tgt, _opts.dupes ? _opts.coalescenceLimit : nullptr);
}

void BedLiftover::convert(istream *in, int bedType) { scan(in, bedType); }

/* Liftover::visitLine */
void BedLiftover::visitLine() {
    if (_opts.psl && _bedLine._bedType < 12) _bedLine.expandToBed12();   /* as halLiftover: simpler PSL */
    _outBedLines.clear();
    _srcSeq = _src->findSequence(_bedLine._chrName);
    if (_srcSeq < 0) {
        if (_missed.insert(_bedLine._chrName).second)
            cerr << "Unable to find sequence " << _bedLine._chrName << " in genome " << _src->name() << endl;
        return;
    } else if (_bedLine._end > _src->sequenceLength((uint32_t)_srcSeq)) {
        cerr << "Skipping interval with endpoint " << _bedLine._end << "because sequence " << _bedLine._chrName
             << " has length " << _src->sequenceLength((uint32_t)_srcSeq) << endl;
        return;
    } else if (_bedLine._bedType > 9 && _bedLine._blocks.empty()) {
        cerr << "Skipping input line with 0 blocks" << endl;
        return;
    }
    _mappedBlocks.clear();
    if (_bedLine._bedType <= 9) {
        liftBedInterval(_mappedBlocks);
    } else {
        liftBlockIntervals();
    }
    if (!_mappedBlocks.empty() && _bedLine._bedType > 9) assignBlocksToIntervals();
    if (_bedLine._bedType <= 9) _outBedLines = _mappedBlocks;       /* writeBlocksAsIntervals */
    cleanResults();
    _outBedLines.sort(hal::BedLineSrcLess());
    for (hal::BedLine &b : _outBedLines) {
        if (_opts.psl) b.writePSL(*_out, _opts.pslWithName);
        else b.write(*_out);
    }
}

/* BlockLiftover::liftInterval */
void BedLiftover::liftBedInterval(BedList &mappedBedLines) {
    vector<MSeg> segs = mappedSegments(_src, (uint32_t)_srcSeq, _bedLine._start, _bedLine._end, _tgt, _opts.dupes,
                                       _opts.coalescenceLimit, _cursors, _bedLine._strand == '-');
    if (segs.empty()) return;
    int64_t srcOff = _src->sequenceStart((uint32_t)_srcSeq);
    extractBlocks(segs, [&](const vector<size_t> &fragments) {
        uint32_t startSeq = segs[fragments.front()].tSeq;
        const MSeg &front = segs[fragments.front()], &back = segs[fragments.back()];
        int64_t seqStart = _tgt->sequenceStart(startSeq);
        mappedBedLines.push_back(_bedLine);
        hal::BedLine &out = mappedBedLines.back();
        out._blocks.clear();
        out._chrName = _tgt->sequenceName(startSeq);
        out._start = min(min(front.tStart(), front.tEnd()), min(back.tStart(), back.tEnd())) - seqStart;
        out._end = 1 + max(max(front.tStart(), front.tEnd()), max(back.tStart(), back.tEnd())) - seqStart;
        out._strand = front.tRev ? '-' : '+';
        out._srcStart = min(min(front.sStart(), front.sEnd()), min(back.sStart(), back.sEnd()));
        out._srcStrand = front.sRev ? '-' : '+';
        if (_bedLine._strand == '.') {
            out._strand = '.';
            out._srcStrand = '.';
        }
        if (_opts.psl) {   /* BlockLiftover::readPSLInfo */
            out._psl.assign(1, hal::PSLInfo());
            hal::PSLInfo &psl = out._psl[0];
            psl._matches = psl._misMatches = psl._repMatches = psl._nCount = 0;
            psl._qNumInsert = psl._qBaseInsert = psl._tNumInsert = psl._tBaseInsert = 0;
            psl._qSeqName = _src->sequenceName((uint32_t)_srcSeq);
            psl._qSeqSize = (hal_size_t)_src->sequenceLength((uint32_t)_srcSeq);
            psl._qStrand = front.sRev ? '-' : '+';
            psl._qChromOffset = (hal_size_t)srcOff;
            psl._qEnd = (hal_size_t)(out._srcStart + (out._end - out._start));
            psl._tSeqSize = (hal_size_t)_tgt->sequenceLength(startSeq);
            for (size_t f : fragments) {
                const MSeg &m = segs[f];
                countBases(m.sLo - srcOff, m.sHi - m.sLo + 1, m.tSeq, m.tLo - seqStart, !m.parallel(), psl);
            }
        }
    });
}

/* The counts of BlockLiftover::readPSLInfo, base by base and case-sensitive as there
 * (a against A is a mismatch): equal and neither soft-masked, a match; equal otherwise,
 * a repeat match; a target N, an N; else a mismatch.  HAL compares the two in the
 * source's orientation; complementing both keeps equality, case and N, so the counts
 * are the same comparing the source forward with the target forward, or reverse
 * complemented when the two run opposite ways. */
void BedLiftover::countBases(int64_t sStart, int64_t len, uint32_t tSeq, int64_t tStart, bool antiparallel, hal::PSLInfo &psl) {
    _dna.fetch(_src, (uint32_t)_srcSeq, sStart, sStart + len, _sBuf);
    _dna.fetch(_tgt, tSeq, tStart, tStart + len, _tBuf);
    if (antiparallel) reverseComplement(_tBuf);
    for (int64_t j = 0; j < len; j++) {
        char s = _sBuf[(size_t)j], t = _tBuf[(size_t)j];
        if (s == t) {
            if (!hal::isMasked(s) && !hal::isMasked(t)) ++psl._matches;
            else ++psl._repMatches;
        } else if (hal::isMissingData(t)) {
            ++psl._nCount;
        } else {
            ++psl._misMatches;
        }
    }
    _dna.recycle();
}

/* Liftover::liftBlockIntervals */
void BedLiftover::liftBlockIntervals() {
    hal::BedLine original = _bedLine;
    std::sort(_bedLine._blocks.begin(), _bedLine._blocks.end());
    for (const hal::BedBlock &blk : _bedLine._blocks) {
        _bedLine._start = blk._start + original._start;
        _bedLine._end = _bedLine._start + blk._length;
        if (_bedLine._end > _bedLine._start) liftBedInterval(_mappedBlocks);
    }
    _bedLine._start = original._start;
    _bedLine._end = original._end;
}

/* Liftover::assignBlocksToIntervals.  In PSL, a block overlapping its neighbour on the
 * source (a copy) starts a line of its own; in BED copies may share a line. */
void BedLiftover::assignBlocksToIntervals() {
    _mappedBlocks.sort(hal::BedLineSrcLess());
    int64_t prevSrcBlockEnd = -1;
    for (auto blockIt = _mappedBlocks.begin(); blockIt != _mappedBlocks.end(); ++blockIt) {
        auto blockNext = next(blockIt);
        int64_t srcBlockEnd = blockIt->_srcStart + (blockIt->_end - blockIt->_start);
        bool dupe = blockIt->_srcStart < prevSrcBlockEnd || (blockNext != _mappedBlocks.end() && blockNext->_srcStart < srcBlockEnd);
        if (_outBedLines.empty() || (_opts.psl && dupe) || !compatible(_outBedLines.back(), *blockIt))
            _outBedLines.push_back(*blockIt);
        prevSrcBlockEnd = srcBlockEnd;
        hal::BedLine &tgtBed = _outBedLines.back();
        tgtBed._start = min(tgtBed._start, blockIt->_start);
        tgtBed._end = max(tgtBed._end, blockIt->_end);
        hal::BedBlock block;
        block._start = blockIt->_start;
        block._length = blockIt->_end - blockIt->_start;
        tgtBed._blocks.push_back(block);
        if (_opts.psl) {   /* the first block's counts came with the line */
            hal::PSLInfo &psl = tgtBed._psl[0];
            psl._qBlockStarts.push_back(blockIt->_srcStart);
            if (tgtBed._blocks.size() > 1) {
                const hal::PSLInfo &add = blockIt->_psl[0];
                psl._matches += add._matches;
                psl._misMatches += add._misMatches;
                psl._repMatches += add._repMatches;
                psl._nCount += add._nCount;
            }
        }
    }
    for (hal::BedLine &b : _outBedLines)
        for (hal::BedBlock &blk : b._blocks) blk._start -= b._start;
    if (!_outBedLines.empty()) flipBlocks(_outBedLines);
    if (_opts.psl) computePslInserts(_outBedLines);
}

/* Liftover::compatible */
bool BedLiftover::compatible(const hal::BedLine &tgtBed, const hal::BedLine &newBlock) const {
    if (tgtBed._strand != newBlock._strand) return false;
    if (tgtBed._srcStart == newBlock._srcStart) return false;
    const hal::BedBlock &tgtBlock = tgtBed._blocks.back();
    int64_t delta = tgtBed._strand != _bedLine._strand ? tgtBlock._start - newBlock._end
                                                       : newBlock._start - (tgtBlock._start + tgtBlock._length);
    if (delta < 0) return false;
    return tgtBed._chrName == newBlock._chrName;
}

/* Liftover::flipBlocks: blocks ascending in BED; in PSL, in the target strand's order */
void BedLiftover::flipBlocks(BedList &bedList) const {
    for (hal::BedLine &b : bedList) {
        if (b._blocks.size() > 1) {
            int64_t delta = b._blocks[1]._start - (b._blocks[0]._start + b._blocks[0]._length);
            bool flip = _opts.psl ? (b._strand == '-') == (delta >= 0) : delta < 0;
            if (flip) {
                std::reverse(b._blocks.begin(), b._blocks.end());
                if (_opts.psl) std::reverse(b._psl[0]._qBlockStarts.begin(), b._psl[0]._qBlockStarts.end());
            }
        }
    }
}

/* Liftover::computePSLInserts: gaps between consecutive blocks on each side (copies
 * that overlap on the source count no gap) */
void BedLiftover::computePslInserts(BedList &bedList) const {
    for (hal::BedLine &b : bedList) {
        hal::PSLInfo &psl = b._psl[0];
        psl._qNumInsert = psl._qBaseInsert = psl._tNumInsert = psl._tBaseInsert = 0;
        for (size_t k = 1; k < b._blocks.size(); k++) {
            /* the earlier and later block on each strand */
            size_t tp = k - 1, tn = k;
            if (b._strand == '-') swap(tp, tn);
            int64_t gap = b._blocks[tn]._start - (b._blocks[tp]._start + (int64_t)b._blocks[tp]._length);
            if (gap > 0) {
                ++psl._tNumInsert;
                psl._tBaseInsert += (hal_size_t)gap;
            }
            size_t qp = k - 1, qn = k;
            if (psl._qStrand == '-') swap(qp, qn);
            gap = psl._qBlockStarts[qn] >= psl._qBlockStarts[qp] + (int64_t)b._blocks[qp]._length
                      ? psl._qBlockStarts[qn] - (psl._qBlockStarts[qp] + (int64_t)b._blocks[qp]._length)
                      : 0;
            if (gap > 0) {
                ++psl._qNumInsert;
                psl._qBaseInsert += (hal_size_t)gap;
            }
        }
    }
}

/* Liftover::cleanResults; in PSL the source start and end from the blocks */
void BedLiftover::cleanResults() {
    if (_bedLine._bedType <= 6) return;
    for (auto i = _outBedLines.begin(); i != _outBedLines.end();) {
        auto j = next(i);
        if (_bedLine._thickStart != 0 || _bedLine._thickEnd != 0) {
            i->_thickStart = i->_start;
            i->_thickEnd = i->_end;
        }
        if (_bedLine._bedType > 9 && i->_blocks.empty()) {
            _outBedLines.erase(i);
        } else if (_bedLine._bedType > 9 && _opts.psl) {
            hal::PSLInfo &psl = i->_psl[0];
            i->_srcStart = numeric_limits<hal_index_t>::max();
            psl._qEnd = 0;
            for (size_t k = 0; k < psl._qBlockStarts.size(); ++k) {
                i->_srcStart = min(i->_srcStart, psl._qBlockStarts[k]);
                psl._qEnd = max(psl._qEnd, (hal_size_t)psl._qBlockStarts[k] + i->_blocks[k]._length);
            }
        }
        i = j;
    }
}
}
