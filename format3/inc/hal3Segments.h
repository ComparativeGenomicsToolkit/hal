/*
 * HAL format 3: a genome's branches as HAL's segments, for writing an alignment back to
 * HAL (hal convert from format 3).  No HAL code: segments as plain arrays.
 *
 * HAL cuts a genome with children into one bottom segmentation shared by every child,
 * and each child into top segments that each align, whole, to one bottom segment.  From
 * format 3's runs: the parent's bottom breakpoints are its sequences' ends and both ends
 * of the parent interval of every run of every child -- the common refinement of the
 * children's branches -- so a child run, cut at the breakpoints inside it, is a series
 * of top segments each covering one bottom segment; the stretches between a child's runs
 * are top segments with no parent.  Copies of one parent base in a child (top segments
 * on the same bottom segment) are linked in a ring in child order, and the bottom
 * segment points to the first -- the smallest child coordinate, the rule format 3 reads
 * HAL's canonical paralog by.  Within one bottom segment the canonical copy cannot
 * change, so the per-base rule and the per-segment pointer agree.
 */
#ifndef _HAL3SEGMENTS_H
#define _HAL3SEGMENTS_H

#include "hal3Alignment.h"

#include <cstdint>
#include <vector>

namespace hal3 {

/* Positions are genome coordinates (sequence coordinates offset by sequenceStart). */
struct TopSegments {
    std::vector<int64_t> start, length;
    std::vector<int64_t> parent;         /* index in the parent's bottom segments; -1: none */
    std::vector<uint8_t> reversed;       /* aligned to the parent's reverse strand */
    std::vector<int64_t> nextParalogy;   /* the next copy on the same bottom segment; -1: none */
    std::vector<uint64_t> perSequence;   /* how many in each sequence, in order */
    size_t size() const { return start.size(); }
};

struct BottomSegments {
    std::vector<int64_t> start, length;
    std::vector<uint64_t> perSequence;
    /* per child (the genome's children in order), per bottom segment: the child's
     * canonical top segment on it, -1 for none, and whether it is reversed */
    std::vector<std::vector<int64_t>> child;
    std::vector<std::vector<uint8_t>> childReversed;
    size_t size() const { return start.size(); }
};

/* p's bottom segments and each of its children's top segments (in p->children()
 * order).  p must have children.  Throws std::runtime_error. */
void branchSegments(const Genome *p, BottomSegments &bottoms, std::vector<TopSegments> &tops);
}

#endif
