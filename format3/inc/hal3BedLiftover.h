/*
 * HAL format 3: liftover of BED files, written as halLiftover writes them.
 *
 * BedLiftover writes BED (or PSL) exactly as halLiftover does, reproducing its
 * BlockLiftover grouping of mapped pieces into output lines (which depends only on
 * coordinates, not on how HAL happened to segment the genomes), its handling of BED
 * lines of 3 to 12 columns, and its PSL lines: every input line made BED12, a mapped
 * block that overlaps another on the source starting a line of its own, and the bases
 * of each block compared (matches, repeat matches, mismatches, N).  It reads BED with
 * HAL's own scanner (halBedScanner.h), so it is kept out of the public API.
 */
#ifndef _HAL3BEDLIFTOVER_H
#define _HAL3BEDLIFTOVER_H

#include "hal3Liftover.h"
#include "halBedScanner.h"

#include <iostream>
#include <list>
#include <set>
#include <string>
#include <vector>

namespace hal3 {

struct BedLiftoverOptions {
    bool dupes = true;                          /* every copy of a duplicated base */
    bool psl = false;                           /* PSL lines instead of BED */
    bool pslWithName = false;                   /* PSL, each line after its BED name */
    const Genome *coalescenceLimit = nullptr;   /* see liftInterval (hal3Liftover.h) */
};

class BedLiftover : public hal::BedScanner {
  public:
    /* PSL reads both genomes' DNA.  Throws std::runtime_error if the coalescence limit
     * is not the source and target's lowest common ancestor or above it. */
    BedLiftover(const Alignment &alignment, const Genome *src, const Genome *tgt, const BedLiftoverOptions &opts,
                std::ostream *out);
    /* bedType 0: infer from the first line, as halLiftover */
    void convert(std::istream *in, int bedType);

  protected:
    void visitLine() override;

  private:
    typedef std::list<hal::BedLine> BedList;
    const Genome *_src, *_tgt;
    BedLiftoverOptions _opts;
    std::ostream *_out;
    DnaReader _dna;
    std::string _sBuf, _tBuf;
    int64_t _srcSeq = -1;
    std::set<std::string> _missed;
    BedList _mappedBlocks, _outBedLines;
    CursorCache _cursors;

    void liftBedInterval(BedList &mapped);
    void liftBlockIntervals();
    void assignBlocksToIntervals();
    bool compatible(const hal::BedLine &tgtBed, const hal::BedLine &newBlock) const;
    void flipBlocks(BedList &bedList) const;
    void computePslInserts(BedList &bedList) const;
    void cleanResults();
    /* add the comparison of source bases [sStart, sStart+len) of the source sequence to
     * target bases [tStart, ...) of tSeq, read the other way when antiparallel */
    void countBases(int64_t sStart, int64_t len, uint32_t tSeq, int64_t tStart, bool antiparallel, hal::PSLInfo &psl);
};
}

#endif
