/*
 * hal paf: the alignment of one genome (or several) to another, through the tree, as PAF.
 *
 * The aligned bases are hal liftover's, in the blocks hal liftover --outPSL makes
 * (liftBlocks, hal3BedLiftover.h).  Only the grouping of blocks into lines is its own:
 * liftover's, made for the blocks of a BED12 line, adds a block only to the line made
 * last, across any gap, which over a whole chromosome breaks a line at every block that
 * maps elsewhere and bridges jumps of megabases.  Here blocks are taken in source order
 * and each joins the open line, on its target sequence and strand, that it continues
 * with the smallest gaps, of at most --maxGap on each genome.
 */
#include "hal3Alignment.h"
#include "hal3BedLiftover.h"
#include "hal3Cli.h"
#include "hal3Walk.h"

#include <algorithm>
#include <cstdint>
#include <fstream>
#include <getopt.h>
#include <iostream>
#include <map>
#include <memory>
#include <set>
#include <sstream>

using namespace std;

namespace hal3 {

static const char *PAF_USAGE =
    "usage: hal paf [options] <alignment> <srcGenome[,srcGenome...]> <tgtGenome> [out.paf]\n"
    "Each source genome aligned to tgtGenome as PAF (query the source, target tgtGenome), with a\n"
    "cg:Z: CIGAR on every line.  The aligned bases are those hal liftover maps, in the ungapped\n"
    "blocks hal liftover --outPSL makes.  Blocks are taken in source order, and each joins the\n"
    "line, on its target sequence and strand, that it continues with the smallest gaps of at\n"
    "most --maxGap bases on each genome, or else starts a line; a line never spans two source\n"
    "sequences (or --bed lines).  Column 10 counts the aligned bases that are the same, case\n"
    "aside (only A, C, G and T match); column 11 is the aligned bases plus the gaps.  out.paf\n"
    "is stdout if not given.\n"
    "options:\n"
    "  --bed FILE       only these intervals of the source sequences (BED, three columns or\n"
    "                   more; one source genome)\n"
    "  --noDupes        do not map between duplications: one target copy per base, as\n"
    "                   hal liftover --noDupes\n"
    "  --coalescenceLimit G  as hal liftover: also map to the source's paralogs whose lineages\n"
    "                   meet its own at or below G.  Ignored with --noDupes\n"
    "  --maxGap N       the longest gap a line bridges, on either genome (default 100000)\n"
    "  --onlySequenceNames  name sequences alone (default Genome.Sequence, as hal2paf)\n"
    "  --threads N      source sequences (or --bed lines) on N threads at once; the output is\n"
    "                   the same for any N\n"
    "  -h, --help\n";

namespace {

/* the source bases to align, chained on their own */
struct Unit {
    const Genome *g;
    uint32_t seq;
    int64_t start, end;
};

struct PafOptions {
    bool dupes = true, fullNames = true;
    int64_t maxGap = 100000;
    const Genome *coalescenceLimit = nullptr;
};

/* a line: blocks (indices, in source order) on one target sequence and strand */
struct Chain {
    uint32_t tgtSeq;
    bool reversed;
    int64_t srcEnd, tgtLo, tgtHi;   /* source end; target extent [tgtLo, tgtHi) */
    vector<size_t> blocks;
};

inline char upper(char c) { return (c >= 'a' && c <= 'z') ? (char)(c - ('a' - 'A')) : c; }

/* Block k joins the open chain on its target sequence and strand that it continues with
 * gaps in [0, maxGap] on both genomes, the smallest total (the earliest made of equals),
 * or starts one.  Chains the source has left more than maxGap behind are closed. */
vector<Chain> chainBlocks(const vector<LiftBlock> &blocks, int64_t maxGap) {
    vector<Chain> chains;
    map<pair<uint32_t, bool>, vector<size_t>> open;   /* chain numbers, oldest first */
    for (size_t k = 0; k < blocks.size(); k++) {
        const LiftBlock &b = blocks[k];
        vector<size_t> &cands = open[make_pair(b.tgtSeq, b.reversed)];
        size_t best = SIZE_MAX, kept = 0;
        int64_t bestGap = 0;
        for (size_t c : cands) {
            const Chain &ch = chains[c];
            int64_t sGap = b.srcStart - ch.srcEnd;
            if (sGap > maxGap) continue;   /* closed: later blocks start later still */
            cands[kept++] = c;
            int64_t tGap = b.reversed ? ch.tgtLo - (b.tgtStart + b.length) : b.tgtStart - ch.tgtHi;
            if (sGap >= 0 && tGap >= 0 && tGap <= maxGap && (best == SIZE_MAX || sGap + tGap < bestGap)) {
                best = c;
                bestGap = sGap + tGap;
            }
        }
        cands.resize(kept);
        if (best == SIZE_MAX) {
            best = chains.size();
            chains.push_back(Chain{b.tgtSeq, b.reversed, 0, b.tgtStart, b.tgtStart + b.length, {}});
            cands.push_back(best);
        }
        Chain &ch = chains[best];
        ch.srcEnd = b.srcStart + b.length;
        ch.tgtLo = min(ch.tgtLo, b.tgtStart);
        ch.tgtHi = max(ch.tgtHi, b.tgtStart + b.length);
        ch.blocks.push_back(k);
    }
    return chains;
}

class PafWriter {
  public:
    PafWriter(const Alignment &alignment, const Genome *tgt, const PafOptions &opts)
        : _tgt(tgt), _opts(opts), _dna(alignment) {}

    /* the PAF lines of one unit */
    string lines(const Unit &u) {
        _blocks.clear();
        liftBlocks(u.g, u.seq, u.start, u.end, _tgt, _opts.dupes, _opts.dupes ? _opts.coalescenceLimit : nullptr,
                   _cursors, _blocks);
        sort(_blocks.begin(), _blocks.end(), [](const LiftBlock &a, const LiftBlock &b) {
            if (a.srcStart != b.srcStart) return a.srcStart < b.srcStart;
            if (a.tgtSeq != b.tgtSeq) return a.tgtSeq < b.tgtSeq;
            if (a.tgtStart != b.tgtStart) return a.tgtStart < b.tgtStart;
            if (a.reversed != b.reversed) return !a.reversed;
            return a.length < b.length;
        });
        ostringstream os;
        string srcName = (_opts.fullNames ? u.g->name() + "." : string()) + u.g->sequenceName(u.seq);
        for (const Chain &c : chainBlocks(_blocks, _opts.maxGap)) write(os, u, srcName, c);
        _dna.recycle();
        return os.str();
    }

  private:
    const Genome *_tgt;
    PafOptions _opts;
    DnaReader _dna;
    CursorCache _cursors{(size_t)4 << 20, 64};
    vector<LiftBlock> _blocks;
    string _sBuf, _tBuf;
    vector<pair<int64_t, char>> _ops;

    /* the bases of block b that are the same on both genomes, case aside */
    int64_t matches(const Unit &u, const LiftBlock &b) {
        _dna.fetch(u.g, u.seq, b.srcStart, b.srcStart + b.length, _sBuf);
        _dna.fetch(_tgt, b.tgtSeq, b.tgtStart, b.tgtStart + b.length, _tBuf);
        if (b.reversed) reverseComplement(_tBuf);
        int64_t n = 0;
        for (size_t i = 0; i < _sBuf.size(); i++) {
            char s = upper(_sBuf[i]);
            n += s == upper(_tBuf[i]) && (s == 'A' || s == 'C' || s == 'G' || s == 'T');
        }
        return n;
    }

    void op(int64_t n, char kind) {
        if (n <= 0) return;
        if (!_ops.empty() && _ops.back().second == kind) _ops.back().first += n;
        else _ops.emplace_back(n, kind);
    }

    /* One line.  The CIGAR goes along the target forward: on '-', along the source
     * backward (PAF's reverse complemented query). */
    void write(ostream &os, const Unit &u, const string &srcName, const Chain &c) {
        _ops.clear();
        int64_t same = 0, gaps = 0, aligned = 0;
        for (size_t i = 0; i < c.blocks.size(); i++) {
            const LiftBlock &b = _blocks[c.blocks[i]];
            if (i > 0) {
                const LiftBlock &p = _blocks[c.blocks[i - 1]];
                int64_t sGap = b.srcStart - (p.srcStart + p.length);
                int64_t tGap = b.reversed ? p.tgtStart - (b.tgtStart + b.length) : b.tgtStart - (p.tgtStart + p.length);
                op(sGap, 'I');
                op(tGap, 'D');
                gaps += sGap + tGap;
            }
            op(b.length, 'M');
            aligned += b.length;
            same += matches(u, b);
        }
        if (c.reversed) reverse(_ops.begin(), _ops.end());
        const LiftBlock &first = _blocks[c.blocks.front()];
        os << srcName << '\t' << u.g->sequenceLength(u.seq) << '\t' << first.srcStart << '\t' << c.srcEnd << '\t'
           << (c.reversed ? '-' : '+') << '\t' << (_opts.fullNames ? _tgt->name() + "." : string())
           << _tgt->sequenceName(c.tgtSeq) << '\t' << _tgt->sequenceLength(c.tgtSeq) << '\t' << c.tgtLo << '\t'
           << c.tgtHi << '\t' << same << '\t' << aligned + gaps << "\t255\tcg:Z:";
        for (const auto &o : _ops) os << o.first << o.second;
        os << '\n';
    }
};

/* the intervals of a BED file on src's sequences, in file order */
vector<Unit> readBed(const string &path, const Genome *src) {
    ifstream in(path);
    if (!in) throw runtime_error("cannot open " + path);
    vector<Unit> units;
    set<string> missing;
    string line;
    for (size_t n = 1; getline(in, line); n++) {
        if (line.empty() || line[0] == '#' || line.compare(0, 5, "track") == 0 || line.compare(0, 7, "browser") == 0)
            continue;
        istringstream ls(line);
        string chrom;
        int64_t start, end;
        if (!(ls >> chrom >> start >> end) || start < 0 || end < start)
            throw runtime_error(path + " line " + to_string(n) + ": not a BED interval");
        int64_t seq = src->findSequence(chrom);
        if (seq < 0) {
            if (missing.insert(chrom).second)
                cerr << "hal paf: no sequence " << chrom << " in " << src->name() << ": its intervals are skipped" << endl;
            continue;
        }
        if (end > src->sequenceLength((uint32_t)seq))
            throw runtime_error(path + " line " + to_string(n) + ": ends past " + chrom + "'s end");
        if (end > start) units.push_back(Unit{src, (uint32_t)seq, start, end});
    }
    return units;
}
}

int main_paf(int argc, char **argv) {
    return runCommand("paf", [&]() {
        PafOptions opts;
        string bedPath, limitName;
        int64_t threads = 1;
        enum { NO_DUPES = 1000, BED, COALESCENCE_LIMIT, MAX_GAP, ONLY_SEQUENCE_NAMES, THREADS };
        static const option longOpts[] = {{"bed", required_argument, nullptr, BED},
                                          {"noDupes", no_argument, nullptr, NO_DUPES},
                                          {"coalescenceLimit", required_argument, nullptr, COALESCENCE_LIMIT},
                                          {"maxGap", required_argument, nullptr, MAX_GAP},
                                          {"onlySequenceNames", no_argument, nullptr, ONLY_SEQUENCE_NAMES},
                                          {"threads", required_argument, nullptr, THREADS},
                                          {"help", no_argument, nullptr, 'h'},
                                          {nullptr, 0, nullptr, 0}};
        int c;
        while ((c = getopt_long(argc, argv, "h", longOpts, nullptr)) != -1) {
            switch (c) {
            case BED: bedPath = optarg; break;
            case NO_DUPES: opts.dupes = false; break;
            case COALESCENCE_LIMIT: limitName = optarg; break;
            case MAX_GAP: opts.maxGap = parseInt("maxGap", optarg); break;
            case ONLY_SEQUENCE_NAMES: opts.fullNames = false; break;
            case THREADS: threads = parseInt("threads", optarg); break;
            case 'h': cout << PAF_USAGE; return 0;
            default: throw CliError("bad option");
            }
        }
        if (argc - optind < 3 || argc - optind > 4) throw CliError("expected 3 or 4 arguments, got " + to_string(argc - optind));
        if (opts.maxGap < 0) throw CliError("--maxGap must not be negative");
        if (threads < 1) throw CliError("--threads must be positive");
        Alignment alignment(argv[optind]);
        const Genome *tgt = alignment.genome(argv[optind + 2]);
        if (!tgt) throw runtime_error(string("tgtGenome, ") + argv[optind + 2] + ", not found in alignment");
        vector<const Genome *> sources;
        {
            istringstream ss(argv[optind + 1]);
            string name;
            while (getline(ss, name, ',')) {
                const Genome *g = alignment.genome(name);
                if (!g) throw runtime_error("srcGenome, " + name + ", not found in alignment");
                if (g == tgt) throw runtime_error("srcGenome " + name + " is the target");
                sources.push_back(g);
            }
        }
        if (sources.empty()) throw CliError("no source genome");
        if (!bedPath.empty() && sources.size() > 1) throw CliError("--bed takes one source genome");
        if (!limitName.empty() && !(opts.coalescenceLimit = alignment.genome(limitName)))
            throw runtime_error("coalescence limit genome " + limitName + " not found in alignment");
        vector<const Genome *> withDna = sources;
        withDna.push_back(tgt);
        for (const Genome *g : withDna) {
            const GenomeEntry *e = alignment.manifest().find(g->name());
            if (!e || e->dnaPath.empty()) throw runtime_error("hal paf needs DNA, and " + g->name() + " has none in this alignment");
            if (opts.dupes) checkCoalescenceLimit(g, tgt, opts.coalescenceLimit);
        }

        vector<Unit> units;
        if (!bedPath.empty()) {
            units = readBed(bedPath, sources[0]);
        } else {
            for (const Genome *g : sources)
                for (uint32_t s = 0; s < g->numSequences(); s++)
                    if (g->sequenceLength(s) > 0) units.push_back(Unit{g, s, 0, g->sequenceLength(s)});
        }

        ofstream outFile;
        ostream *out = &cout;
        string outPath = argc - optind == 4 ? argv[optind + 3] : "stdout";
        if (outPath != "stdout" && outPath != "-") {
            outFile.open(outPath);
            if (!outFile) throw runtime_error("cannot open " + outPath);
            out = &outFile;
        }
        vector<unique_ptr<PafWriter>> writers;
        for (int64_t w = 0; w < threads; w++) writers.emplace_back(new PafWriter(alignment, tgt, opts));
        orderedParallel<string>(
            units.size(), (int)threads, [&](size_t k, int w) { return writers[(size_t)w]->lines(units[k]); },
            [&](size_t, string &text) { out->write(text.data(), (streamsize)text.size()); });
        out->flush();
        if (!*out) throw runtime_error("write to " + outPath + " failed");
        return 0;
    });
}
}
