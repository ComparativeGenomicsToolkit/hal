/*
 * hal wig: scores on the universal axis (hal maf --universal --axisRow, or phyloU's own
 * output), projected onto genomes -- each base gets its column's score.
 *
 * The scores are streamed.  First every base of every genome asked for is mapped to its
 * column -- up to its top base, then through the axis -- as pieces sorted by column, and
 * the axis is freed.  Then the wigs are read once, each on a thread, and each block of
 * columns read is copied to the bases its pieces hold.  Memory is the branches lifted
 * through (the .hgn files of the targets and the ancestors, read whole first), the axis
 * and the pieces while the bases are mapped, then the branches, the pieces and a score
 * per base of each genome, whatever the wigs' size.
 */
#include "hal3Alignment.h"
#include "hal3Cli.h"
#include "hal3Liftover.h"
#include "hal3TextOut.h"
#include "hal3Universal.h"
#include "hal3Walk.h"

#include <algorithm>
#include <cerrno>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <functional>
#include <getopt.h>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <numeric>
#include <set>
#include <sstream>
#include <sys/stat.h>
#include <tuple>
#include <unistd.h>
#include <unordered_map>
#include <zlib.h>

using namespace std;

namespace hal3 {

static const char *WIG_USAGE =
    "usage: hal wig [options] <alignment> <axis.wig[,more.wig...]> <genome[,genome...]> <out>\n"
    "Scores of universal columns -- a wig on the axis of hal maf --universal --axisRow, as\n"
    "phyloP --wig-scores or phyloU gives for it -- projected onto genomes: each base gets the\n"
    "score of the column it is in.  The axis options must be the export's (or phyloU's).  A\n"
    "base in no column (a leaf's base with no parent, without --leafInsertions; with\n"
    "--noDupes, a leaf's copy that is not the canonical one) or in a column with no score\n"
    "gets none.\n"
    "The wigs (comma-separated; gzip read as such; - stdin) are read once, each on a thread,\n"
    "and may be any number of pieces of the axis, such as phyloU's windows: each must cover\n"
    "its own stretch of each axis sequence, apart from the others'.  Several genomes\n"
    "(comma-separated) are projected at once, the axis built once: out is then a directory\n"
    "(made if missing) holding GENOME.wig for each.  For one genome, out is a file, - for\n"
    "stdout, or an existing directory.  A file named .gz is BGZF-compressed (read by gzip,\n"
    "indexed by tabix); --bgzip compresses any output, a directory's as GENOME.wig.gz.\n"
    "Sequences are named as the genome's (--ucscSequenceNames: genome.sequence).  The\n"
    "output is the same for any --threads.\n"
    "Memory: the branches lifted through (the .hgn files of the targets and the ancestors,\n"
    "read whole first), the axis and the mapping while the bases are mapped (together tens\n"
    "of GB for hundreds of genomes), then the branches, 24 bytes per piece of the mapping\n"
    "and 4 per base of each genome.\n"
    "options (as the export's):\n"
    "  --noDupes            columns with one copy per genome\n"
    "  --leafInsertions     leaves' bases with no parent have columns\n"
    "  --rootGenome R       the axis's backbone is R, not the root\n"
    "  --excludeGenomes a,b these leaves have no rows\n"
    "options:\n"
    "  --decimals N         digits after the point (default 3, as phyloP)\n"
    "  --ucscSequenceNames  name sequences genome.sequence\n"
    "  --axisSizes FILE     also write each axis sequence's columns, as chrom.sizes\n"
    "  --bgzip              BGZF output, whatever the name (e.g. to stdout)\n"
    "  --threads N          threads for every step (default 1)\n"
    "  -h, --help\n";

namespace {

/* Pieces are cut at multiples of CELL columns, and the wigs are read a cell at a time. */
const int64_t CELL = (int64_t)1 << 15;
/* The axis is planned in chunks of this many columns, and the genomes lifted in windows
 * of this many bases, and written in blocks of this many. */
const int64_t PLAN_CHUNK = (int64_t)1 << 24, LIFT_WINDOW = (int64_t)4 << 20, WRITE_BLOCK = (int64_t)1 << 20;

double secondsSince(chrono::steady_clock::time_point t) { return chrono::duration<double>(chrono::steady_clock::now() - t).count(); }

/* A run of the axis: the top bases of a genome with codes [code, code+len) at columns
 * [col, col+len) of axis sequence `range` (decreasing codes when rev). */
struct Run {
    int64_t code, col;
    uint32_t len;
    uint32_t rangeRev;   /* range << 1 | rev */
    uint32_t range() const { return rangeRev >> 1; }
    bool rev() const { return (rangeRev & 1) != 0; }
};

/* Columns [col, col+len) of an axis sequence, all in one cell, hold bases of sequence
 * seq of genome target: pos at col, then pos+1, pos+2 ... (pos-1 ... when down). */
struct Piece {
    int64_t col, pos;
    uint32_t seq;
    uint16_t len;        /* 1 .. CELL */
    uint16_t targetDown; /* target << 1 | down */
    uint32_t target() const { return targetDown >> 1; }
    bool down() const { return (targetDown & 1) != 0; }
};
bool pieceLess(const Piece &a, const Piece &b) {
    if (a.col != b.col) return a.col < b.col;
    if (a.targetDown != b.targetDown) return a.targetDown < b.targetDown;
    if (a.seq != b.seq) return a.seq < b.seq;
    return a.pos < b.pos;
}

struct Target {
    const Genome *genome;
    string outPath;
    vector<int64_t> offset;   /* per sequence, into score */
    vector<float> score;      /* per base; NaN: none */
    uint64_t inColumns = 0, projected = 0;
};

/* A number as atof reads it: for plain decimals of up to 15 digits and 22 after the
 * point the quotient of two exact doubles, which is the correctly rounded value. */
double parseNumber(const char *p, const char *end) {
    static const double POW10[23] = {1e0,  1e1,  1e2,  1e3,  1e4,  1e5,  1e6,  1e7,  1e8,  1e9,  1e10, 1e11,
                                     1e12, 1e13, 1e14, 1e15, 1e16, 1e17, 1e18, 1e19, 1e20, 1e21, 1e22};
    const char *q = p;
    while (q < end && (*q == ' ' || *q == '\t')) q++;
    bool neg = false;
    if (q < end && (*q == '-' || *q == '+')) neg = *q++ == '-';
    uint64_t m = 0;
    int digits = 0, frac = 0;
    bool any = false;
    while (q < end && *q >= '0' && *q <= '9') {
        m = m * 10 + (uint64_t)(*q++ - '0');
        any = true;
        if (m != 0) digits++;
    }
    if (q < end && *q == '.') {
        q++;
        while (q < end && *q >= '0' && *q <= '9') {
            m = m * 10 + (uint64_t)(*q++ - '0');
            any = true;
            frac++;
            if (m != 0) digits++;
        }
    }
    const char *r = q;
    while (r < end && (*r == ' ' || *r == '\t' || *r == '\r')) r++;
    if (any && r == end && digits <= 15 && frac <= 22) {
        double v = (double)m / POW10[frac];
        return neg ? -v : v;
    }
    string s(p, end);
    return atof(s.c_str());
}

/* A wig read line by line, through zlib (plain or gzip). */
class LineReader {
  public:
    explicit LineReader(const string &path) : _path(path) {
        _f = path == "-" ? gzdopen(dup(0), "rb") : gzopen(path.c_str(), "rb");
        if (!_f) throw runtime_error("cannot open " + path);
        gzbuffer(_f, 1 << 20);
        _buf.resize((size_t)4 << 20);
    }
    ~LineReader() {
        if (_f) gzclose(_f);
    }
    LineReader(const LineReader &) = delete;
    LineReader &operator=(const LineReader &) = delete;
    /* the next line, without its newline, in [b, e); false at the end */
    bool next(const char *&b, const char *&e) {
        for (;;) {
            const char *nl = (const char *)memchr(_buf.data() + _pos, '\n', _len - _pos);
            if (nl) {
                b = _buf.data() + _pos;
                e = nl;
                _pos = (size_t)(nl - _buf.data()) + 1;
                return true;
            }
            if (_eof) {
                if (_pos == _len) return false;
                b = _buf.data() + _pos;
                e = _buf.data() + _len;
                _pos = _len;
                return true;
            }
            memmove(_buf.data(), _buf.data() + _pos, _len - _pos);
            _len -= _pos;
            _pos = 0;
            if (_len == _buf.size()) _buf.resize(_buf.size() * 2);
            int k = gzread(_f, _buf.data() + _len, (unsigned)min(_buf.size() - _len, (size_t)1 << 30));
            if (k <= 0) {
                /* a gzip stream cut short ends with 0 too, and only gzerror tells */
                int err = Z_OK;
                const char *msg = gzerror(_f, &err);
                if (k < 0 || err != Z_OK) throw runtime_error("cannot read " + _path + ": " + msg);
                _eof = true;
            }
            _len += (size_t)k;
        }
    }

  private:
    string _path;
    gzFile _f = nullptr;
    vector<char> _buf;
    size_t _pos = 0, _len = 0;
    bool _eof = false;
};

/* One wig, read into the targets' scores through the pieces. */
struct WigResult {
    set<uint32_t> named;                                  /* axis sequences it names */
    map<uint32_t, pair<int64_t, int64_t>> extent;         /* per axis sequence: the positions it gives, [lo, hi) */
    uint64_t values = 0;
};

WigResult readWig(const string &path, const unordered_map<string, uint32_t> &rangeOf, const vector<int64_t> &rangeCols,
                  const vector<vector<Piece>> &pieces, vector<Target> &targets) {
    WigResult res;
    LineReader in(path);
    /* the cell's values, where given says one was (nan too: the last value given wins) */
    vector<float> block((size_t)CELL);
    vector<char> given((size_t)CELL, 0);
    uint32_t blockRange = 0;
    int64_t cell = -1, touchedLo = 0, touchedHi = 0;
    /* the block's scores to the bases of its cell's pieces */
    auto flush = [&]() {
        if (cell < 0) return;
        const vector<Piece> &pv = pieces[blockRange];
        const int64_t c0 = cell * CELL;
        auto it = lower_bound(pv.begin(), pv.end(), c0, [](const Piece &p, int64_t x) { return p.col < x; });
        for (; it != pv.end() && it->col < c0 + CELL; ++it) {
            if (it->col + it->len <= c0 + touchedLo || it->col >= c0 + touchedHi) continue;
            Target &t = targets[it->target()];
            float *dst = t.score.data() + t.offset[it->seq];
            const float *src = block.data() + (it->col - c0);
            const char *has = given.data() + (it->col - c0);
            const int64_t step = it->down() ? -1 : 1;
            int64_t pos = it->pos;
            for (int i = 0; i < it->len; i++, pos += step)
                if (has[i]) dst[pos] = src[i];
        }
        fill(given.begin() + touchedLo, given.begin() + touchedHi, 0);
        cell = -1;
    };
    set<string> unknown;
    bool have = false;   /* a section is open, of a known sequence */
    uint32_t range = 0;
    int64_t pos = -1, step = 1, span = 1;
    bool fixed = true;
    uint64_t lineNo = 0;
    pair<int64_t, int64_t> *ext = nullptr;
    const char *b, *e;
    while (in.next(b, e)) {
        lineNo++;
        if (b == e || *b == '#' || (e - b >= 5 && !memcmp(b, "track", 5)) || (e - b >= 7 && !memcmp(b, "browser", 7))) continue;
        if ((e - b >= 9 && !memcmp(b, "fixedStep", 9)) || (e - b >= 12 && !memcmp(b, "variableStep", 12))) {
            fixed = *b == 'f';
            map<string, string> kv;
            stringstream ss(string(b, e));
            string w;
            ss >> w;
            while (ss >> w) {
                size_t eq = w.find('=');
                if (eq != string::npos) kv[w.substr(0, eq)] = w.substr(eq + 1);
            }
            auto r = rangeOf.find(kv["chrom"]);
            if (r == rangeOf.end()) {
                unknown.insert(kv["chrom"]);
                have = false;
            } else {
                have = true;
                range = r->second;
                res.named.insert(range);
                auto x = res.extent.emplace(range, make_pair(numeric_limits<int64_t>::max(), numeric_limits<int64_t>::min()));
                ext = &x.first->second;
            }
            pos = fixed ? stoll(kv.count("start") ? kv["start"] : "1") - 1 : -1;
            step = kv.count("step") ? stoll(kv["step"]) : 1;
            span = kv.count("span") ? stoll(kv["span"]) : 1;
            if (span < 1 || (fixed && step < 1)) throw runtime_error(path + " line " + to_string(lineNo) + ": step and span must be positive");
            continue;
        }
        if (!have && unknown.empty()) throw runtime_error(path + " line " + to_string(lineNo) + ": data before a fixedStep or variableStep line");
        int64_t at;
        float v;
        if (fixed) {
            v = (float)parseNumber(b, e);
            at = pos;
            pos += step;
        } else {
            string s(b, e);
            char *rest;
            at = strtoll(s.c_str(), &rest, 10) - 1;
            v = (float)parseNumber(s.c_str() + (rest - s.c_str()), s.c_str() + s.size());
        }
        if (!have) continue;
        res.values++;
        for (int64_t k = at; k < at + span; k++) {
            if (k < 0 || k >= rangeCols[range])
                throw runtime_error(path + " line " + to_string(lineNo) + ": position " + to_string(k + 1) + " is past its axis sequence");
            if (range != blockRange || k / CELL != cell) {
                flush();
                blockRange = range;
                cell = k / CELL;
                touchedLo = CELL;
                touchedHi = 0;
            }
            const int64_t i = k - cell * CELL;
            block[(size_t)i] = v;
            given[(size_t)i] = 1;
            touchedLo = min(touchedLo, i);
            touchedHi = max(touchedHi, i + 1);
        }
        ext->first = min(ext->first, at);
        ext->second = max(ext->second, at + span);
    }
    flush();
    if (!unknown.empty())
        throw runtime_error(path + ": " + *unknown.begin() + (unknown.size() > 1 ? " (and others)" : "") +
                            " is not an axis sequence of this alignment with these options");
    return res;
}

vector<string> splitCommas(const string &s) {
    vector<string> out;
    stringstream ss(s);
    string x;
    while (getline(ss, x, ','))
        if (!x.empty()) out.push_back(x);
    return out;
}

bool isDirectory(const string &path) {
    struct stat st;
    return stat(path.c_str(), &st) == 0 && S_ISDIR(st.st_mode);
}

/* g's scores as fixedStep runs (step 1), in WRITE_BLOCK blocks formatted -- and for BGZF
 * compressed -- on threads and written in order: the same bytes for any thread count.
 * scoreOf(seq) is the sequence's scores (NaN: none), or null when it has none.  decimals
 * below 0: %g (six significant digits).  outPath "-" or "stdout" is stdout; a name ending
 * .gz, or bgzip, is BGZF.  Returns the values written. */
uint64_t writeScores(const Genome *g, const function<const float *(uint32_t)> &scoreOf, const string &outPath, bool bgzip, bool ucsc,
                     int decimals, int threads) {
    struct Block {
        uint32_t seq;
        int64_t start, end;
    };
    vector<Block> blocks;
    for (uint32_t q = 0; q < g->numSequences(); q++)
        if (scoreOf(q))
            for (int64_t s = 0; s < g->sequenceLength(q); s += WRITE_BLOCK)
                blocks.push_back(Block{q, s, min(g->sequenceLength(q), s + WRITE_BLOCK)});
    const bool toStdout = outPath == "stdout" || outPath == "-";
    const bool bgzf = bgzip || (outPath.size() > 3 && outPath.compare(outPath.size() - 3, 3, ".gz") == 0);
    FileSink out(toStdout ? string("stdout") : outPath);
    uint64_t written = 0;
    orderedParallel<pair<string, uint64_t>>(
        blocks.size(), threads,
        [&](size_t k) {
            const Block &bl = blocks[k];
            const string name = ucsc ? g->name() + "." + g->sequenceName(bl.seq) : string(g->sequenceName(bl.seq));
            const float *sc = scoreOf(bl.seq);
            pair<string, uint64_t> r("", 0);
            char buf[64];
            bool open = bl.start > 0 && !std::isnan(sc[bl.start - 1]);
            for (int64_t x = bl.start; x < bl.end; x++) {
                const float v = sc[x];
                if (std::isnan(v)) {
                    open = false;
                    continue;
                }
                if (!open) {
                    snprintf(buf, sizeof buf, "start=%lld step=1\n", (long long)(x + 1));
                    r.first += "fixedStep chrom=" + name + " " + buf;
                    open = true;
                }
                int k2 = decimals < 0 ? snprintf(buf, sizeof buf, "%g\n", (double)v)
                                      : snprintf(buf, sizeof buf, "%.*f\n", decimals, (double)v);
                r.first.append(buf, (size_t)k2);
                r.second++;
            }
            if (bgzf) {   /* each block compressed on its own, so the same for any thread count */
                StringSink z;
                TextOut text(z, true);
                text.put(r.first);
                text.finish();
                r.first.swap(z.bytes);
            }
            return r;
        },
        [&](size_t, pair<string, uint64_t> &r) {
            out.write(r.first.data(), r.first.size());
            written += r.second;
        });
    if (bgzf) writeBgzfEof(out);
    out.close();
    return written;
}
}

int main_wig(int argc, char **argv) {
    return runCommand("wig", [&]() {
        bool dupes = true, leafInsertions = false, ucsc = false, bgzip = false;
        string rootGenome, axisSizes;
        vector<string> exclude;
        int64_t decimals = 3, threads = 1;
        enum { NO_DUPES = 1000, LEAF_INSERTIONS, ROOT_GENOME, EXCLUDE_GENOMES, DECIMALS, UCSC, AXIS_SIZES, BGZIP, THREADS };
        static const option longOpts[] = {{"noDupes", no_argument, nullptr, NO_DUPES},
                                          {"leafInsertions", no_argument, nullptr, LEAF_INSERTIONS},
                                          {"rootGenome", required_argument, nullptr, ROOT_GENOME},
                                          {"excludeGenomes", required_argument, nullptr, EXCLUDE_GENOMES},
                                          {"decimals", required_argument, nullptr, DECIMALS},
                                          {"ucscSequenceNames", no_argument, nullptr, UCSC},
                                          {"axisSizes", required_argument, nullptr, AXIS_SIZES},
                                          {"bgzip", no_argument, nullptr, BGZIP},
                                          {"threads", required_argument, nullptr, THREADS},
                                          {"help", no_argument, nullptr, 'h'},
                                          {nullptr, 0, nullptr, 0}};
        int c;
        optind = 1;
        while ((c = getopt_long(argc, argv, "h", longOpts, nullptr)) != -1) {
            switch (c) {
            case NO_DUPES: dupes = false; break;
            case LEAF_INSERTIONS: leafInsertions = true; break;
            case ROOT_GENOME: rootGenome = optarg; break;
            case EXCLUDE_GENOMES:
                for (const string &x : splitCommas(optarg)) exclude.push_back(x);
                break;
            case DECIMALS: decimals = parseInt("decimals", optarg); break;
            case UCSC: ucsc = true; break;
            case AXIS_SIZES: axisSizes = optarg; break;
            case BGZIP: bgzip = true; break;
            case THREADS: threads = parseInt("threads", optarg); break;
            case 'h': cout << WIG_USAGE; return 0;
            default: throw CliError("bad option");
            }
        }
        if (argc - optind != 4) throw CliError("expected 4 arguments, got " + to_string(argc - optind));
        if (decimals < 0 || decimals > 9 || threads < 1) throw CliError("--decimals must be 0 to 9, --threads positive");
        const auto started = chrono::steady_clock::now();
        Alignment aln(argv[optind]);
        const vector<string> wigs = splitCommas(argv[optind + 1]), names = splitCommas(argv[optind + 2]);
        const string outPath = argv[optind + 3];
        if (wigs.empty()) throw CliError("no wig given");
        if (names.empty()) throw CliError("no genome given");
        if (count(wigs.begin(), wigs.end(), string("-")) > 1) throw CliError("- (stdin) given twice");
        if (set<string>(wigs.begin(), wigs.end()).size() != wigs.size()) throw CliError("a wig is given twice");
        if (set<string>(names.begin(), names.end()).size() != names.size()) throw CliError("a genome is given twice");
        if (names.size() > 32767) throw CliError("at most 32767 genomes at once");
        const bool toDirectory = names.size() > 1 || (outPath != "-" && outPath != "stdout" && isDirectory(outPath));
        if (toDirectory && (outPath == "-" || outPath == "stdout")) throw CliError("several genomes are written to a directory, not stdout");
        const Genome *backbone = rootGenome.empty() ? aln.root() : aln.genome(rootGenome);
        if (!backbone) throw runtime_error("no genome " + rootGenome);
        set<const Genome *> excluded;
        for (const string &x : exclude) {
            const Genome *g = aln.genome(x);
            if (!g) throw runtime_error("no genome " + x);
            if (!g->children().empty()) throw CliError("only leaves can be excluded (" + x + " is an ancestor)");
            excluded.insert(g);
        }
        vector<Target> targets(names.size());
        for (size_t t = 0; t < names.size(); t++) {
            const Genome *g = aln.genome(names[t]);
            if (!g) throw runtime_error("no genome " + names[t]);
            bool below = false;
            for (const Genome *a = g; a; a = a->parent()) below = below || a == backbone;
            if (!below) throw runtime_error(g->name() + " is not in the subtree of " + backbone->name());
            if (excluded.count(g)) throw CliError(g->name() + " is excluded: it has no rows");
            targets[t].genome = g;
            targets[t].outPath = toDirectory ? outPath + "/" + g->name() + (bgzip ? ".wig.gz" : ".wig") : outPath;
        }
        if (toDirectory && !isDirectory(outPath) && mkdir(outPath.c_str(), 0777) != 0 && !isDirectory(outPath))
            throw runtime_error("cannot make the directory " + outPath + ": " + strerror(errno));

        /* the targets' branches, read whole first (each base is lifted through them), then
         * the axis, every column of it: the backbone's sequences, then the flankless */
        auto t0 = chrono::steady_clock::now();
        vector<const Genome *> lifted;
        for (const Target &t : targets) lifted.push_back(t.genome);
        aln.holdGenomeFiles(lifted, (int)threads);
        const double targetHoldSecs = secondsSince(t0);   /* counted in the index's time */
        unique_ptr<UniversalIndex> index(new UniversalIndex(aln, backbone, leafInsertions, dupes, excluded, false, (int)threads));
        const double indexSecs = secondsSince(t0), holdSecs = targetHoldSecs + index->holdSeconds(), liftSecs = index->liftSeconds(),
                     sortSecs = index->sortSeconds();
        const uint64_t heldBytes = aln.heldBytes();
        vector<TopRange> topRanges;
        for (uint32_t q = 0; q < backbone->numSequences(); q++) topRanges.push_back(TopRange{0, q, 0, backbone->sequenceLength(q)});
        unique_ptr<UniversalPlanner> plan(new UniversalPlanner(*index, topRanges, true, PLAN_CHUNK));
        plan->run((int)threads);
        const size_t nRanges = plan->ranges().size();
        vector<int64_t> rangeU0(nRanges, -1), rangeCols(nRanges, 0);
        for (size_t k = 0; k < plan->chunks(); k++) {
            const UniversalPlanner::Chunk &ch = plan->chunk(k);
            if (rangeU0[ch.range] < 0) rangeU0[ch.range] = ch.u0;
            rangeCols[ch.range] += ch.cols;
        }
        if (nRanges >= ((uint32_t)1 << 31)) throw runtime_error("the axis has too many sequences");
        unordered_map<string, uint32_t> rangeOf;
        vector<string> rangeName(nRanges);
        for (size_t r = 0; r < nRanges; r++) {
            const TopRange &t = plan->ranges()[r];
            const Genome *g = index->genome(t.g);
            rangeName[r] = "_axis." + g->name() + "." + g->sequenceName(t.seq);
            rangeOf[rangeName[r]] = (uint32_t)r;
        }
        if (!axisSizes.empty()) {
            FILE *f = fopen(axisSizes.c_str(), "w");
            if (!f) throw runtime_error("cannot write " + axisSizes);
            for (size_t r = 0; r < nRanges; r++) fprintf(f, "%s\t%lld\n", rangeName[r].c_str(), (long long)rangeCols[r]);
            if (fclose(f) != 0) throw runtime_error("cannot write " + axisSizes);
        }
        const double axisSecs = secondsSince(t0);

        /* the runs of top bases, by code, of the genomes a base of a target can top out
         * in: the targets and their ancestors.  In chunk order, as one pass would give
         * them: batches of consecutive chunks count theirs, then write them in place. */
        t0 = chrono::steady_clock::now();
        vector<vector<Run>> runs((size_t)index->genomes());
        vector<int> pathOf((size_t)index->genomes(), -1);
        vector<size_t> path;
        for (const Target &t : targets)
            for (const Genome *a = t.genome; a; a = a == backbone ? nullptr : a->parent()) {
                const size_t r = (size_t)index->rank(a);
                if (pathOf[r] < 0) {
                    pathOf[r] = (int)path.size();
                    path.push_back(r);
                }
            }
        {
            const size_t nc = plan->chunks(), np = path.size();
            vector<size_t> cut{0};   /* batches [cut[b], cut[b+1]) of about equal columns */
            const int64_t want = max<int64_t>(1, plan->columns() / (16 * threads));
            int64_t acc = 0;
            for (size_t k = 0; k < nc; k++)
                if ((acc += plan->chunk(k).cols) >= want || k + 1 == nc) {
                    cut.push_back(k + 1);
                    acc = 0;
                }
            const size_t nb = cut.size() - 1;
            vector<uint64_t> at(nb * np, 0);   /* per batch, per genome on the path: its count, then where it goes */
            /* each thread counts in its own row, copied to or from at once a batch: batches
             * next to each other share cache lines */
            vector<vector<Segment>> segs((size_t)threads);
            vector<vector<uint64_t>> rows((size_t)threads, vector<uint64_t>(np));
            parallelEach(nb, (int)threads, [&](size_t b, int w) {
                vector<uint64_t> &c = rows[(size_t)w];
                fill(c.begin(), c.end(), 0);
                for (size_t k = cut[b]; k < cut[b + 1]; k++) {
                    plan->segments(k, segs[(size_t)w]);
                    for (const Segment &sg : segs[(size_t)w])
                        if (pathOf[(size_t)sg.g] >= 0) c[(size_t)pathOf[(size_t)sg.g]]++;
                }
                copy(c.begin(), c.end(), at.begin() + (ptrdiff_t)(b * np));
            });
            vector<uint64_t> total(np, 0);
            for (size_t p = 0; p < np; p++)
                for (size_t b = 0; b < nb; b++) {
                    const uint64_t n = at[b * np + p];
                    at[b * np + p] = total[p];
                    total[p] += n;
                }
            parallelEach(np, (int)threads, [&](size_t p, int) { runs[path[p]].resize(total[p]); });
            parallelEach(nb, (int)threads, [&](size_t b, int w) {
                vector<uint64_t> &c = rows[(size_t)w];
                copy(at.begin() + (ptrdiff_t)(b * np), at.begin() + (ptrdiff_t)((b + 1) * np), c.begin());
                for (size_t k = cut[b]; k < cut[b + 1]; k++) {
                    const UniversalPlanner::Chunk &ch = plan->chunk(k);
                    plan->segments(k, segs[(size_t)w]);
                    for (const Segment &sg : segs[(size_t)w]) {
                        const int p = pathOf[(size_t)sg.g];
                        if (p >= 0)
                            runs[(size_t)sg.g][c[(size_t)p]++] = Run{index->code(sg.g, sg.seq, sg.pos), ch.u0 - rangeU0[ch.range] + sg.u, (uint32_t)sg.len,
                                                              (uint32_t)ch.range << 1 | (uint32_t)sg.rev};
                    }
                }
            });
        }
        const double placeSecs = secondsSince(t0);
        uint64_t nRuns = 0;
        for (const auto &v : runs) nRuns += v.size();
        parallelEach(runs.size(), (int)threads, [&](size_t g, int) {
            auto less = [](const Run &a, const Run &b) { return a.code < b.code; };
            if (!is_sorted(runs[g].begin(), runs[g].end(), less)) sort(runs[g].begin(), runs[g].end(), less);
        });
        const double runSecs = secondsSince(t0);

        /* every base of every target up to its top, and through the runs to its column:
         * pieces, by axis sequence */
        t0 = chrono::steady_clock::now();
        struct Window {
            uint32_t target, seq;
            int64_t start, end;
        };
        vector<Window> windows;
        for (size_t t = 0; t < targets.size(); t++) {
            const Genome *g = targets[t].genome;
            for (uint32_t q = 0; q < g->numSequences(); q++)
                for (int64_t s = 0; s < g->sequenceLength(q); s += LIFT_WINDOW)
                    windows.push_back(Window{(uint32_t)t, q, s, min(g->sequenceLength(q), s + LIFT_WINDOW)});
        }
        vector<unique_ptr<CursorCache>> caches;
        for (int64_t w = 0; w < threads; w++) caches.emplace_back(new CursorCache((size_t)4 << 20, 64));
        vector<vector<Piece>> pieces(nRanges);
        uint64_t nPieces = 0;
        double consumeSecs = 0;
        orderedParallel<vector<pair<uint32_t, Piece>>>(
            windows.size(), (int)threads,
            [&](size_t k, int w) {
                const Window &win = windows[k];
                const Genome *target = targets[win.target].genome;
                CursorCache &cursors = *caches[(size_t)w];
                vector<LiftPiece> cur, next, unmapped;
                vector<pair<const Genome *, vector<LiftPiece>>> tops;
                /* up to each base's top: where its column comes from */
                cur.assign(1, LiftPiece{win.start, win.seq, win.start, win.end - win.start, false});
                for (const Genome *a = target; !cur.empty(); a = a->parent()) {
                    if (a == backbone) {
                        tops.emplace_back(a, cur);
                        break;
                    }
                    unmapped.clear();
                    liftUpBranch(a, cur, next, &unmapped, cursors, !dupes);
                    if (!unmapped.empty()) tops.emplace_back(a, unmapped);
                    cur.swap(next);
                }
                vector<pair<uint32_t, Piece>> out;   /* by axis sequence, then column: the consumer copies runs of them */
                for (auto &tp : tops) {
                    const int rank = index->rank(tp.first);
                    if (rank < 0 || (rank > 0 && !index->covered(rank))) continue;   /* the backbone: every base a column */
                    const vector<Run> &rv = runs[(size_t)rank];
                    for (const LiftPiece &p : tp.second) {
                        /* the runs overlapping the top bases [tgtStart, +length) of sequence tgtSeq */
                        const int64_t lo = index->code(rank, p.tgtSeq, p.tgtStart), hi = lo + p.length;
                        auto it = upper_bound(rv.begin(), rv.end(), lo, [](int64_t x, const Run &r) { return x < r.code; });
                        if (it != rv.begin()) --it;
                        for (; it != rv.end() && it->code < hi; ++it) {
                            const int64_t a = max(lo, it->code), b = min(hi, it->code + (int64_t)it->len);
                            if (a >= b) continue;
                            /* the piece's top bases i0 .. i0+n-1 are the run's k0 .. k0+n-1 */
                            const int64_t n = b - a, i0 = a - lo, k0 = a - it->code;
                            auto posOf = [&](int64_t i) { return p.reversed ? p.srcStart + p.length - 1 - i : p.srcStart + i; };
                            int64_t col0, pos0;
                            bool down;
                            if (!it->rev()) {
                                col0 = it->col + k0;
                                pos0 = posOf(i0);
                                down = p.reversed;
                            } else {
                                col0 = it->col + (int64_t)it->len - k0 - n;
                                pos0 = posOf(i0 + n - 1);
                                down = !p.reversed;
                            }
                            for (int64_t x = col0; x < col0 + n;) {
                                const int64_t m = min(col0 + n, (x / CELL + 1) * CELL) - x;
                                const int64_t px = down ? pos0 - (x - col0) : pos0 + (x - col0);
                                out.push_back({it->range(), Piece{x, px, win.seq, (uint16_t)m, (uint16_t)(win.target << 1 | (uint32_t)down)}});
                                x += m;
                            }
                        }
                    }
                }
                sort(out.begin(), out.end(), [](const pair<uint32_t, Piece> &x, const pair<uint32_t, Piece> &y) {
                    return x.first != y.first ? x.first < y.first : pieceLess(x.second, y.second);
                });
                return out;
            },
            [&](size_t, vector<pair<uint32_t, Piece>> &out) {
                const auto c0 = chrono::steady_clock::now();
                for (size_t i = 0, j; i < out.size(); i = j) {
                    for (j = i + 1; j < out.size() && out[j].first == out[i].first;) j++;
                    vector<Piece> &v = pieces[out[i].first];
                    if (v.capacity() < v.size() + (j - i)) v.reserve(max(2 * v.capacity(), v.size() + (j - i)));
                    for (size_t x = i; x < j; x++) v.push_back(out[x].second);
                }
                nPieces += out.size();
                consumeSecs += secondsSince(c0);
            });
        const double mapSecs = secondsSince(t0);
        caches.clear();
        /* the axis is no longer needed */
        runs = vector<vector<Run>>();
        plan.reset();
        index.reset();
        parallelEach(nRanges, (int)threads, [&](size_t r, int) {
            if (!is_sorted(pieces[r].begin(), pieces[r].end(), pieceLess)) sort(pieces[r].begin(), pieces[r].end(), pieceLess);
            pieces[r].shrink_to_fit();
        });
        const double pieceSecs = secondsSince(t0);

        /* the scores: each wig on a thread, into every target's bases */
        t0 = chrono::steady_clock::now();
        for (Target &t : targets) {
            const Genome *g = t.genome;
            const uint32_t n = g->numSequences();
            t.offset.resize(n);
            int64_t total = 0;
            for (uint32_t q = 0; q < n; q++) {
                t.offset[q] = total;
                total += g->sequenceLength(q);
            }
            t.score.assign((size_t)total, numeric_limits<float>::quiet_NaN());
        }
        vector<char> named(nRanges, 0);
        vector<tuple<uint32_t, int64_t, int64_t, size_t>> extents;   /* axis sequence, [lo, hi), wig */
        uint64_t values = 0;
        orderedParallel<WigResult>(
            wigs.size(), (int)threads, [&](size_t k) { return readWig(wigs[k], rangeOf, rangeCols, pieces, targets); },
            [&](size_t k, WigResult &r) {
                for (uint32_t x : r.named) named[x] = 1;
                for (const auto &x : r.extent)
                    if (x.second.first < x.second.second) extents.emplace_back(x.first, x.second.first, x.second.second, k);
                values += r.values;
            });
        sort(extents.begin(), extents.end());
        for (size_t i = 1; i < extents.size(); i++) {
            const auto &a = extents[i - 1], &b = extents[i];
            if (get<0>(a) == get<0>(b) && get<1>(b) < get<2>(a))
                throw runtime_error(wigs[get<3>(a)] + "'s scores on " + rangeName[get<0>(a)] + " span " + to_string(get<1>(a) + 1) + "-" +
                                    to_string(get<2>(a)) + " and " + wigs[get<3>(b)] + "'s " + to_string(get<1>(b) + 1) + "-" +
                                    to_string(get<2>(b)) + ": each wig must cover its own stretch of each axis sequence, apart from the others'");
        }
        for (size_t r = 0; r < nRanges; r++)
            if (named[r])
                for (const Piece &p : pieces[r]) targets[p.target()].inColumns += p.len;
        pieces = vector<vector<Piece>>();
        const double wigSecs = secondsSince(t0);

        /* each target's scores, as fixedStep runs, formatted in blocks on the threads */
        t0 = chrono::steady_clock::now();
        for (Target &t : targets) {
            const Genome *g = t.genome;
            t.projected = writeScores(
                g, [&](uint32_t q) { return (const float *)(t.score.data() + t.offset[q]); }, t.outPath, bgzip, ucsc, (int)decimals,
                (int)threads);
            vector<float>().swap(t.score);
            cerr << "hal wig: " << g->name() << ": " << t.inColumns << " bases in columns of the wig's axis sequences, " << t.projected
                 << " with a score" << endl;
        }
        const double writeSecs = secondsSince(t0);
        char line[512];
        snprintf(line, sizeof line,
                 "hal wig: %lld axis columns in %zu sequences (%.0f s: index %.0f (%.1f GB of branches read %.0f, lift %.0f, sort %.0f), plan %.0f); "
                 "%llu runs (%.0f s: placed %.0f); %llu pieces for %zu genomes (%.0f s: mapped %.0f, of it collected %.0f); %llu scores from %zu wigs (%.0f s); "
                 "written (%.0f s); %.0f s in all",
                 (long long)accumulate(rangeCols.begin(), rangeCols.end(), (int64_t)0), nRanges, axisSecs, indexSecs, heldBytes / 1e9, holdSecs,
                 liftSecs, sortSecs, axisSecs - indexSecs,
                 (unsigned long long)nRuns, runSecs, placeSecs,
                 (unsigned long long)nPieces, targets.size(), pieceSecs, mapSecs, consumeSecs, (unsigned long long)values, wigs.size(), wigSecs, writeSecs,
                 secondsSince(started));
        cerr << line << endl;
        return 0;
    });
}

/* ---------------------------------------------------------------- hal liftover --wig */

namespace {

/* A wig on genome g's sequences: per sequence its scores (NaN: none; empty when the wig
 * names none of it).  fixedStep and variableStep, with span; the last value given for a
 * base wins.  Sequences are g's names, or genome.sequence. */
vector<vector<float>> readGenomeWig(const string &path, const Genome *g, uint64_t &values) {
    vector<vector<float>> sc(g->numSequences());
    LineReader in(path);
    const string prefix = g->name() + ".";
    bool have = false, fixed = true, seen = false;
    uint32_t seq = 0;
    int64_t pos = -1, step = 1, span = 1;
    uint64_t lineNo = 0;
    values = 0;
    const char *b, *e;
    while (in.next(b, e)) {
        lineNo++;
        if (b == e || *b == '#' || (e - b >= 5 && !memcmp(b, "track", 5)) || (e - b >= 7 && !memcmp(b, "browser", 7))) continue;
        if ((e - b >= 9 && !memcmp(b, "fixedStep", 9)) || (e - b >= 12 && !memcmp(b, "variableStep", 12))) {
            fixed = *b == 'f';
            map<string, string> kv;
            stringstream ss(string(b, e));
            string w;
            ss >> w;
            while (ss >> w) {
                size_t eq = w.find('=');
                if (eq != string::npos) kv[w.substr(0, eq)] = w.substr(eq + 1);
            }
            const string chrom = kv["chrom"];
            int64_t q = g->findSequence(chrom);
            if (q < 0 && chrom.compare(0, prefix.size(), prefix) == 0) q = g->findSequence(chrom.substr(prefix.size()));
            if (q < 0) throw runtime_error(path + " line " + to_string(lineNo) + ": " + chrom + " is not a sequence of " + g->name());
            seq = (uint32_t)q;
            have = seen = true;
            if (sc[seq].empty()) sc[seq].assign((size_t)g->sequenceLength(seq), numeric_limits<float>::quiet_NaN());
            pos = fixed ? stoll(kv.count("start") ? kv["start"] : "1") - 1 : -1;
            step = kv.count("step") ? stoll(kv["step"]) : 1;
            span = kv.count("span") ? stoll(kv["span"]) : 1;
            if (span < 1 || (fixed && step < 1)) throw runtime_error(path + " line " + to_string(lineNo) + ": step and span must be positive");
            continue;
        }
        if (!have) throw runtime_error(path + " line " + to_string(lineNo) + ": data before a fixedStep or variableStep line");
        int64_t at;
        float v;
        if (fixed) {
            v = (float)parseNumber(b, e);
            at = pos;
            pos += step;
        } else {
            string s(b, e);
            char *rest;
            at = strtoll(s.c_str(), &rest, 10) - 1;
            v = (float)parseNumber(s.c_str() + (rest - s.c_str()), s.c_str() + s.size());
        }
        values++;
        vector<float> &dst = sc[seq];
        for (int64_t k = at; k < at + span; k++) {
            if (k < 0 || k >= (int64_t)dst.size())
                throw runtime_error(path + " line " + to_string(lineNo) + ": position " + to_string(k + 1) + " is past the end of " +
                                    g->sequenceName(seq));
            dst[(size_t)k] = v;
        }
    }
    if (!seen) throw runtime_error(path + " has no fixedStep or variableStep section");
    return sc;
}

/* stretches of the source to lift: runs of scored bases, cut into items of about
 * LIFT_ITEM bases (small runs grouped) */
const int64_t LIFT_ITEM = (int64_t)1 << 20;
struct SrcSpan {
    uint32_t seq;
    int64_t start, end;
};
}

void liftoverWig(const Alignment &aln, const Genome *src, const string &wigPath, const vector<const Genome *> &targets,
                 const string &outPath, const WigLiftoverOptions &o) {
    const bool toDirectory = targets.size() > 1 || (outPath != "-" && outPath != "stdout" && isDirectory(outPath));
    if (toDirectory && (outPath == "-" || outPath == "stdout")) throw CliError("several genomes are written to a directory, not stdout");
    const Genome *limit = o.dupes ? o.coalescenceLimit : nullptr;
    for (const Genome *t : targets) checkCoalescenceLimit(src, t, limit);

    uint64_t values = 0;
    const vector<vector<float>> srcScore = readGenomeWig(wigPath, src, values);
    vector<vector<SrcSpan>> items(1);
    int64_t inItem = 0;
    for (uint32_t q = 0; q < srcScore.size(); q++) {
        const vector<float> &v = srcScore[q];
        for (int64_t x = 0; x < (int64_t)v.size();) {
            if (std::isnan(v[(size_t)x])) {
                x++;
                continue;
            }
            int64_t y = x;
            while (y < (int64_t)v.size() && !std::isnan(v[(size_t)y]) && y - x < LIFT_ITEM - inItem) y++;
            items.back().push_back(SrcSpan{q, x, y});
            inItem += y - x;
            if (inItem >= LIFT_ITEM) {
                items.emplace_back();
                inItem = 0;
            }
            x = y;
        }
    }
    if (items.back().empty()) items.pop_back();

    if (toDirectory && !isDirectory(outPath) && mkdir(outPath.c_str(), 0777) != 0 && !isDirectory(outPath))
        throw runtime_error("cannot make the directory " + outPath + ": " + strerror(errno));
    const int threads = (int)max<int64_t>(1, o.threads);
    for (const Genome *t : targets) {
        /* each target base: the maximum of the scores lifted to it (any order gives it) */
        vector<vector<float>> tgtScore(t->numSequences());
        vector<unique_ptr<CursorCache>> caches((size_t)threads);
        typedef vector<pair<uint32_t, LiftPiece>> Lifted;
        orderedParallel<Lifted>(
            items.size(), threads,
            [&](size_t k, int w) {
                if (!caches[(size_t)w]) caches[(size_t)w].reset(new CursorCache());
                Lifted out;
                vector<LiftPiece> pieces;
                for (const SrcSpan &sp : items[k]) {
                    pieces.clear();
                    liftInterval(src, sp.seq, sp.start, sp.end, t, o.dupes, pieces, caches[(size_t)w].get(), limit);
                    for (const LiftPiece &p : pieces) out.push_back({sp.seq, p});
                }
                return out;
            },
            [&](size_t, Lifted &lifted) {
                for (const auto &sp : lifted) {
                    const LiftPiece &p = sp.second;
                    const float *sv = srcScore[sp.first].data() + p.srcStart;
                    vector<float> &dv = tgtScore[p.tgtSeq];
                    if (dv.empty()) dv.assign((size_t)t->sequenceLength(p.tgtSeq), numeric_limits<float>::quiet_NaN());
                    for (int64_t i = 0; i < p.length; i++) {
                        const float v = sv[i];
                        if (std::isnan(v)) continue;
                        float &d = dv[(size_t)(p.reversed ? p.tgtStart + p.length - 1 - i : p.tgtStart + i)];
                        if (std::isnan(d) || v > d) d = v;
                    }
                }
            });
        const string path = toDirectory ? outPath + "/" + t->name() + (o.bgzip ? ".wig.gz" : ".wig") : outPath;
        uint64_t written = writeScores(
            t, [&](uint32_t q) { return tgtScore[q].empty() ? (const float *)nullptr : (const float *)tgtScore[q].data(); }, path,
            o.bgzip, o.ucsc, o.decimals, threads);
        cerr << "hal liftover: " << values << " values of " << src->name() << " in, " << written << " bases of " << t->name()
             << " with a score out" << endl;
    }
}
}
