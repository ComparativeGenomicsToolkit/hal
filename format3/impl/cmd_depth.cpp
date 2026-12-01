/*
 * hal depth: the alignment depth of each base of a genome, as halAlignmentDepth: a wig
 * of, for each base, how many other genomes have a base in its column.  The column is
 * hal maf's (every descendant of the highest ancestral base the base reaches, paralogs
 * included), which is the universal column the base lies in, so a duplication never
 * selects a copy (notes: alignment-stats-framework.md):
 *
 *   default          genomes with at least one base in the column; the reference's own
 *                    other copies add nothing
 *   --countDupes     bases: every other base of the column, the reference's other copies
 *                    included (hal2maf's column height, less one)
 *   --onlyOrthologs  only what liftover to each genome's common ancestor with the
 *                    reference reaches (orthologs, as halLiftover and hal coverage map),
 *                    not what is present only through the other copy of an older
 *                    duplication
 *   --copies         the base's copy number in its own genome (1 when single copy)
 *
 * Chunks of the reference are lifted on their own (TreeWalk, as hal coverage), and the
 * values written in order: the output is the same for any --threads.
 */
#include "hal3Alignment.h"
#include "hal3Cli.h"
#include "hal3TextOut.h"
#include "hal3Walk.h"

#include <algorithm>
#include <getopt.h>
#include <iostream>
#include <map>
#include <sstream>

using namespace std;

namespace hal3 {

static const char *DEPTH_USAGE =
    "usage: hal depth [options] <alignment> <refGenome>\n"
    "The alignment depth of each base of refGenome, as halAlignmentDepth: a wig (fixedStep, one\n"
    "value a base) of how many other genomes have a base in its column -- hal maf's column,\n"
    "every descendant of the highest ancestral base it reaches, paralogs included.  Ancestors\n"
    "count, as genomes.  No copy of a duplication is chosen: the modes say which bases count.\n"
    "options:\n"
    "  --countDupes         count bases, not genomes: every other base of the column, the\n"
    "                       reference's own other copies included (as halAlignmentDepth's)\n"
    "  --onlyOrthologs      count only what liftover to each genome's common ancestor with the\n"
    "                       reference reaches (as halLiftover and hal coverage): not genomes\n"
    "                       present only through the other copy of an older duplication\n"
    "  --copies             instead, the base's copy number in its own genome (1: single copy)\n"
    "  --noAncestors        do not count ancestral genomes (a leaf refGenome only)\n"
    "  --targetGenomes a,b  count only these genomes\n"
    "  --rootGenome R       count only the subtree of R (the column stops at R)\n"
    "  --refSequence S      only this sequence of refGenome\n"
    "  --start N            from this position (0-based) of the genome, or of --refSequence\n"
    "  --length N           this many bases (0: to the end)\n"
    "  --step N             a value every N bases (default 1)\n"
    "  --bedGraph           runs of equal value as bedGraph (chrom, start, end, value) instead\n"
    "                       of the wig (with --step 1)\n"
    "  --outWiggle F        the output (default stdout); a name ending .gz is BGZF\n"
    "  --bgzip              BGZF output, whatever the name\n"
    "  --threads N          chunks of the reference on N threads (default 1)\n"
    "  -h, --help\n";

namespace {

enum Mode { GENOMES, BASES, COPIES };

struct DepthOptions {
    Mode mode = GENOMES;
    bool onlyOrthologs = false, bedGraph = false;
    int64_t start = 0, length = 0, step = 1, threads = 1, chunk = 1 << 20;
};

/* The reference ranges halAlignmentDepth prints: [start, start+length) of one sequence,
 * or of the genome's coordinates cut at its sequences, empty sequences left out. */
vector<RefInterval> depthRanges(const Genome *ref, int64_t refSeq, int64_t start, int64_t length) {
    vector<RefInterval> out;
    if (refSeq >= 0) {
        int64_t len = ref->sequenceLength((uint32_t)refSeq);
        if (len == 0) return out;
        if (length == 0) length = len - start;
        if (start < 0 || length < 0 || start + length > len)
            throw runtime_error("range [" + to_string(start) + ", " + to_string(start + length) + ") is out of " +
                                ref->sequenceName((uint32_t)refSeq) + ", of length " + to_string(len));
        if (length > 0) out.push_back(RefInterval{(uint32_t)refSeq, start, start + length});
        return out;
    }
    int64_t total = 0;
    for (uint32_t i = 0; i < ref->numSequences(); i++) total += ref->sequenceLength(i);
    if (length == 0) length = total - start;
    if (start < 0 || length < 0 || start + length > total)
        throw runtime_error("range [" + to_string(start) + ", " + to_string(start + length) + ") is out of " + ref->name() +
                            ", of length " + to_string(total));
    const int64_t end = start + length;
    for (uint32_t i = 0; i < ref->numSequences(); i++) {
        int64_t s = ref->sequenceStart(i), len = ref->sequenceLength(i);
        int64_t lo = max(start, s), hi = min(end, s + len);
        if (len > 0 && lo < hi) out.push_back(RefInterval{i, lo - s, hi - s});
    }
    return out;
}

/* +1 over [a, b) of the chunk [cs, ce), in the difference array d */
void addSpan(vector<int32_t> &d, int64_t cs, int64_t ce, int64_t a, int64_t b) {
    a = max(a, cs);
    b = min(b, ce);
    if (a >= b) return;
    d[(size_t)(a - cs)]++;
    d[(size_t)(b - cs)]--;
}

/* the chunk's value at each base (at the lifted bases; others 0) */
vector<int32_t> chunkValues(const Alignment &aln, const Genome *ref, const WalkOptions &wo, const DepthOptions &o, uint32_t seq,
                            int64_t cs, int64_t ce, const vector<pair<int64_t, int64_t>> &intervals) {
    TreeWalk walk(aln, ref, wo);
    PieceMap pieces;
    walk.lift(seq, intervals, pieces);
    vector<int32_t> d((size_t)(ce - cs + 1), 0);
    for (auto &gp : pieces) {
        const bool isRef = gp.first == ref;
        if (o.mode == COPIES && !isRef) continue;
        if (o.mode == GENOMES && isRef) continue;   /* the reference's copies add no genome */
        if (o.mode == GENOMES) {
            /* the genome once wherever it has any base: the union of its pieces */
            vector<pair<int64_t, int64_t>> spans;
            for (const LiftPiece &p : gp.second) spans.push_back({p.srcStart, p.srcStart + p.length});
            sort(spans.begin(), spans.end());
            int64_t a = -1, b = -1;
            for (auto &sp : spans) {
                if (sp.first > b) {
                    if (a < b) addSpan(d, cs, ce, a, b);
                    a = sp.first;
                    b = sp.second;
                } else {
                    b = max(b, sp.second);
                }
            }
            if (a < b) addSpan(d, cs, ce, a, b);
        } else {
            for (const LiftPiece &p : gp.second) addSpan(d, cs, ce, p.srcStart, p.srcStart + p.length);
        }
    }
    vector<int32_t> v((size_t)(ce - cs));
    int32_t run = 0;
    for (size_t i = 0; i < v.size(); i++) {
        run += d[i];
        v[i] = o.mode == COPIES ? run + 1 : run;
    }
    return v;
}

struct Run {
    uint32_t seq;
    int64_t start, end;
    int32_t value;
};

struct ChunkOut {
    string text;        /* the wig's text (BGZF when asked), or empty for bedGraph */
    vector<Run> runs;   /* bedGraph */
};
}

int main_depth(int argc, char **argv) {
    return runCommand("depth", [&]() {
        DepthOptions o;
        string targets, rootGenome, refSequence, outPath = "stdout";
        bool countDupes = false, copies = false, noAncestors = false, bgzip = false;
        enum {
            COUNT_DUPES = 1000, ONLY_ORTHOLOGS, COPIES_OPT, NO_ANCESTORS, TARGETS, ROOT, REF_SEQUENCE, START, LENGTH, STEP,
            BEDGRAPH, OUT, BGZIP, THREADS, CHUNK
        };
        static const option longOpts[] = {{"countDupes", no_argument, nullptr, COUNT_DUPES},
                                          {"onlyOrthologs", no_argument, nullptr, ONLY_ORTHOLOGS},
                                          {"copies", no_argument, nullptr, COPIES_OPT},
                                          {"noAncestors", no_argument, nullptr, NO_ANCESTORS},
                                          {"targetGenomes", required_argument, nullptr, TARGETS},
                                          {"rootGenome", required_argument, nullptr, ROOT},
                                          {"refSequence", required_argument, nullptr, REF_SEQUENCE},
                                          {"start", required_argument, nullptr, START},
                                          {"length", required_argument, nullptr, LENGTH},
                                          {"step", required_argument, nullptr, STEP},
                                          {"bedGraph", no_argument, nullptr, BEDGRAPH},
                                          {"outWiggle", required_argument, nullptr, OUT},
                                          {"bgzip", no_argument, nullptr, BGZIP},
                                          {"threads", required_argument, nullptr, THREADS},
                                          {"chunk", required_argument, nullptr, CHUNK},
                                          {"help", no_argument, nullptr, 'h'},
                                          {nullptr, 0, nullptr, 0}};
        int c;
        while ((c = getopt_long(argc, argv, "h", longOpts, nullptr)) != -1) {
            switch (c) {
            case COUNT_DUPES: countDupes = true; break;
            case ONLY_ORTHOLOGS: o.onlyOrthologs = true; break;
            case COPIES_OPT: copies = true; break;
            case NO_ANCESTORS: noAncestors = true; break;
            case TARGETS: targets = optarg; break;
            case ROOT: rootGenome = optarg; break;
            case REF_SEQUENCE: refSequence = optarg; break;
            case START: o.start = parseInt("start", optarg); break;
            case LENGTH: o.length = parseInt("length", optarg); break;
            case STEP: o.step = parseInt("step", optarg); break;
            case BEDGRAPH: o.bedGraph = true; break;
            case OUT: outPath = optarg; break;
            case BGZIP: bgzip = true; break;
            case THREADS: o.threads = parseInt("threads", optarg); break;
            case CHUNK: o.chunk = parseInt("chunk", optarg); break;
            case 'h': cout << DEPTH_USAGE; return 0;
            default: throw CliError("bad option");
            }
        }
        if (argc - optind != 2) throw CliError("expected 2 arguments, got " + to_string(argc - optind));
        if (copies && (countDupes || o.onlyOrthologs)) throw CliError("--copies cannot be used with --countDupes or --onlyOrthologs");
        if (!targets.empty() && !rootGenome.empty()) throw CliError("--targetGenomes and --rootGenome cannot be used together");
        if (o.step < 1 || o.threads < 1 || o.chunk < 1) throw CliError("--step, --threads and --chunk must be positive");
        if (o.start < 0 || o.length < 0) throw CliError("--start and --length must not be negative");
        if (o.bedGraph && o.step != 1) throw CliError("--bedGraph needs --step 1");
        o.mode = copies ? COPIES : countDupes ? BASES : GENOMES;

        Alignment aln(argv[optind]);
        const Genome *ref = aln.genome(argv[optind + 1]);
        if (!ref) throw runtime_error(string("Genome ") + argv[optind + 1] + " not found");
        int64_t refSeq = -1;
        if (!refSequence.empty()) {
            refSeq = ref->findSequence(refSequence);
            if (refSeq < 0) throw runtime_error("no sequence " + refSequence + " in " + ref->name());
        }

        WalkOptions wo;
        wo.onlyOrthologs = o.onlyOrthologs;
        wo.ancestors = !noAncestors;
        wo.rootGenome = rootGenome;
        if (!targets.empty()) {
            stringstream ss(targets);
            string t;
            while (getline(ss, t, ','))
                if (!t.empty()) wo.targets.push_back(t);
        }
        if (!rootGenome.empty() && !aln.genome(rootGenome)) throw runtime_error("no genome " + rootGenome);
        { TreeWalk check(aln, ref, wo); }   /* unknown genomes and bad combinations, before any output */

        const vector<RefInterval> ranges = depthRanges(ref, refSeq, o.start, o.length);
        const vector<RefInterval> chunks = chunkIntervals(ranges, o.chunk);
        /* the range each chunk is in: its first chunk writes the wig header */
        vector<size_t> rangeOf(chunks.size());
        for (size_t k = 0, r = 0; k < chunks.size(); k++) {
            while (!(chunks[k].seq == ranges[r].seq && chunks[k].start >= ranges[r].start && chunks[k].end <= ranges[r].end)) r++;
            rangeOf[k] = r;
        }

        const bool toStdout = outPath == "stdout" || outPath == "-";
        const bool bgzf = bgzip || (outPath.size() > 3 && outPath.compare(outPath.size() - 3, 3, ".gz") == 0);
        FileSink sink(toStdout ? string("stdout") : outPath);
        TextOut bedText(sink, bgzf);   /* bedGraph is written by the one consumer */
        Run pending{0, 0, 0, 0};
        bool havePending = false;
        auto putRun = [&](const Run &r) {
            char buf[64];
            int n = snprintf(buf, sizeof buf, "\t%lld\t%lld\t%d\n", (long long)r.start, (long long)r.end, r.value);
            bedText.put(ref->sequenceName(r.seq));
            bedText.put(buf, (size_t)n);
        };

        orderedParallel<ChunkOut>(
            chunks.size(), (int)o.threads,
            [&](size_t k) {
                const RefInterval &ch = chunks[k];
                const RefInterval &rg = ranges[rangeOf[k]];
                /* the bases printed: every step-th from the range's start */
                const int64_t first = rg.start + (ch.start - rg.start + o.step - 1) / o.step * o.step;
                vector<pair<int64_t, int64_t>> intervals;
                if (o.step == 1) {
                    intervals.push_back({ch.start, ch.end});
                } else {
                    for (int64_t x = first; x < ch.end; x += o.step) intervals.push_back({x, x + 1});
                }
                ChunkOut out;
                if (intervals.empty()) return out;
                vector<int32_t> v = chunkValues(aln, ref, wo, o, ch.seq, ch.start, ch.end, intervals);
                if (o.bedGraph) {
                    for (int64_t x = ch.start; x < ch.end;) {
                        int64_t y = x + 1;
                        while (y < ch.end && v[(size_t)(y - ch.start)] == v[(size_t)(x - ch.start)]) y++;
                        out.runs.push_back(Run{ch.seq, x, y, v[(size_t)(x - ch.start)]});
                        x = y;
                    }
                    return out;
                }
                string &t = out.text;
                char buf[32];
                if (ch.start == rg.start) {
                    snprintf(buf, sizeof buf, "%lld", (long long)(rg.start + 1));
                    t += "fixedStep chrom=" + string(ref->sequenceName(ch.seq)) + " start=" + buf + " step=" + to_string(o.step) + "\n";
                }
                for (int64_t x = first; x < ch.end; x += o.step) {
                    int n = snprintf(buf, sizeof buf, "%d\n", v[(size_t)(x - ch.start)]);
                    t.append(buf, (size_t)n);
                }
                if (bgzf) {   /* each chunk compressed on its own: the same for any thread count */
                    StringSink z;
                    TextOut text(z, true);
                    text.put(t);
                    text.finish();
                    t.swap(z.bytes);
                }
                return out;
            },
            [&](size_t, ChunkOut &out) {
                if (!o.bedGraph) {
                    sink.write(out.text.data(), out.text.size());
                    return;
                }
                /* runs continue across chunks of one sequence */
                for (const Run &r : out.runs) {
                    if (havePending && pending.seq == r.seq && pending.end == r.start && pending.value == r.value) {
                        pending.end = r.end;
                        continue;
                    }
                    if (havePending) putRun(pending);
                    pending = r;
                    havePending = true;
                }
            });
        if (o.bedGraph) {
            if (havePending) putRun(pending);
            bedText.finish();
        }
        if (bgzf) writeBgzfEof(sink);
        sink.close();
        return 0;
    });
}
}
