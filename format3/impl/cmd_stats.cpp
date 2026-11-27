/*
 * hal stats: facts about an alignment, as halStats (same options and output where the
 * idea carries over).  Format 3 has no segments: where halStats counts top and bottom
 * segments, this counts runs -- maximal gapless aligned blocks of a genome's branch to
 * its parent.
 */
#include "hal3Alignment.h"
#include "hal3Cli.h"
#include "hal3Liftover.h"
#include "hal3Walk.h"

#include <algorithm>
#include <cctype>
#include <cstring>
#include <getopt.h>
#include <iostream>
#include <memory>
#include <set>
#include <sstream>

using namespace std;

namespace hal3 {

static const char *STATS_USAGE =
    "usage: hal stats [option] <alignment>\n"
    "Facts about an alignment, as halStats.  With no option, a summary: the tree, and per\n"
    "genome its children, length, sequences, runs (gapless aligned blocks of its branch to\n"
    "its parent) and file sizes.  At most one option:\n"
    "  --genomes              the genomes\n"
    "  --tree                 the Newick tree\n"
    "  --root                 the root genome\n"
    "  --children G           G's children\n"
    "  --parent G             G's parent\n"
    "  --branchLength G       the length of the branch above G\n"
    "  --branches             the branches, named by their child genomes\n"
    "  --span A,B,...         the branches of the spanning tree of these genomes: the path\n"
    "                         from A to B for two, tree order for more\n"
    "  --spanRoot A,B,...     as --span, with the spanning tree's root\n"
    "  --sequences G          G's sequences, comma separated\n"
    "  --sequenceStats G      per sequence of G: length, runs, bases aligned to the parent\n"
    "  --chromSizes G         per sequence of G: name and length\n"
    "  --bedSequences G       G's sequences as BED\n"
    "  --runs G               the runs of the branch above G, as BED: sequence, start, end,\n"
    "                         parentSequence:parentStart, 0, strand\n"
    "  --baseComp G,step      base composition of G, sampling every step bases\n"
    "  --genomeMetaData G     G's metadata\n"
    "  --metaData             the alignment's metadata\n"
    "  --assembly             assembly statistics for every genome\n"
    "  --coverage G           per leaf (and G, if an ancestor): the bases of G whose column\n"
    "                         (hal maf's) holds at least 1, 2, ... of its bases (hal coverage\n"
    "                         --columns); genomes in no column with G left out\n"
    "  --allCoverage          --coverage of every leaf by every leaf: From the covering\n"
    "                         genome, To the covered\n"
    "  --percentID G          per genome: of G's columns where G and the genome have one base\n"
    "                         each (not N), the fraction, and number, with the same base\n"
    "with --coverage, --allCoverage and --percentID:\n"
    "  --threads N            count N chunks of the genome at once (default 1); the output\n"
    "                         is the same\n"
    "  -h, --help\n";

namespace {

vector<const Genome *> preorder(const Alignment &aln) {
    vector<const Genome *> out, stack{aln.root()};
    while (!stack.empty()) {
        const Genome *g = stack.back();
        stack.pop_back();
        out.push_back(g);
        for (auto c = g->children().rbegin(); c != g->children().rend(); ++c) stack.push_back(*c);
    }
    return out;
}

const Genome *need(const Alignment &aln, const string &name) {
    const Genome *g = aln.genome(name);
    if (!g) throw runtime_error("Genome " + name + " not found.");
    return g;
}

vector<string> split(const string &s, char sep) {
    vector<string> out;
    stringstream ss(s);
    string t;
    while (getline(ss, t, sep))
        if (!t.empty()) out.push_back(t);
    return out;
}

/* Runs and aligned bases of each of g's sequences, from its .hgn. */
void runsBySequence(const Genome *g, vector<uint64_t> &runs, vector<uint64_t> &bases) {
    uint32_t n = g->numSequences();
    runs.assign(n, 0);
    bases.assign(n, 0);
    for (uint32_t i = 0; i < n; i++)
        forEachRun(g, i, [&](const lmap_hit &h) {
            runs[i]++;
            bases[i] += (uint64_t)h.len;
        });
}

void summary(const Alignment &aln) {
    cout << "\nhal format 3\n" << aln.manifest().newick << "\n\n";
    cout << "GenomeName, NumChildren, Length, NumSequences, NumRuns, GenomeFileBytes, DnaBytes\n";
    for (const Genome *g : preorder(aln)) {
        const GenomeEntry *e = aln.manifest().find(g->name());
        lmap_file_stats st;
        lmap_get_stats(g->hgn(), &st);
        cout << g->name() << ", " << g->children().size() << ", " << e->length << ", " << e->numSequences << ", " << st.runs
             << ", " << e->hgnBytes << ", " << e->dnaBytes << "\n";
    }
    cout << "\n";
}

/* halStats' getGenomesInSpanningTree and printBranchPath */
void span(const Alignment &aln, const vector<string> &names, bool keepRoot) {
    vector<const Genome *> in;
    for (const string &n : names) in.push_back(need(aln, n));
    if (in.empty()) throw CliError("no genomes given");
    const Genome *lca = in[0];
    for (const Genome *g : in) lca = lowestCommonAncestor(lca, g);
    set<const Genome *> tree{lca};
    for (const Genome *g : in)
        for (const Genome *x = g; x != lca; x = x->parent()) tree.insert(x);
    vector<const Genome *> out;
    if (names.size() == 2) {
        /* the path from the first to the second */
        vector<const Genome *> up, down;
        for (const Genome *x = in[0]; x != lca; x = x->parent()) up.push_back(x);
        for (const Genome *x = in[1]; x != lca; x = x->parent()) down.push_back(x);
        out = up;
        out.push_back(lca);
        out.insert(out.end(), down.rbegin(), down.rend());
    } else {
        /* halStats prints a set of genome pointers, whose order is its memory layout;
         * tree preorder here */
        for (const Genome *g : preorder(aln))
            if (tree.count(g)) out.push_back(g);
    }
    for (const Genome *g : out)
        if (keepRoot || (g->parent() && tree.count(g->parent()))) cout << g->name() << " ";
    cout << endl;
}

/* halStats --baseComp: every step-th base of the concatenated genome */
void baseComp(const Alignment &aln, const string &arg) {
    vector<string> t = split(arg, ',');
    int64_t step = 0;
    if (t.size() == 2) step = atoll(t[1].c_str());
    if (step <= 0) throw CliError("Invalid value for --baseComp: " + arg + ".  Must be of format genomeName,step");
    const Genome *g = need(aln, t[0]);
    if (!aln.manifest().find(g->name()) || aln.manifest().find(g->name())->dnaPath.empty())
        throw runtime_error("genome " + g->name() + " has no DNA in this alignment");
    DnaReader dna(aln);
    string c;
    int64_t len = g->sequenceStart(g->numSequences() - 1) + g->sequenceLength(g->numSequences() - 1);
    if (step >= len) step = len - 1;
    uint64_t n[4] = {0, 0, 0, 0};
    uint32_t seq = 0;
    for (int64_t i = 0; i < len; i += step) {
        while (i >= g->sequenceStart(seq) + g->sequenceLength(seq)) seq++;
        int64_t p = i - g->sequenceStart(seq);
        dna.fetch(g, seq, p, p + 1, c, true);
        const char *k = strchr("ACGT", c[0]);
        if (k && c[0]) n[k - "ACGT"]++;
    }
    double total = (double)(n[0] + n[1] + n[2] + n[3]);
    cout << n[0] / total << '\t' << n[1] / total << '\t' << n[2] / total << '\t' << n[3] / total << '\n';
}

/* halStats --assembly, figure for figure (including its integer mean and its median) */
void assembly(const Alignment &aln) {
    cout << "Genome, TotalLength, NumContigs, MinContigLength, MaxContigLength, MeanContigLength, MedianContigLength, N50, L50"
         << endl;
    for (const Genome *g : preorder(aln)) {
        multiset<int64_t> lengths;
        int64_t total = 0;
        for (uint32_t i = 0; i < g->numSequences(); i++) {
            lengths.insert(g->sequenceLength(i));
            total += g->sequenceLength(i);
        }
        int64_t minL = 0, maxL = 0, avg = 0, med = 0;
        if (!lengths.empty()) {
            minL = *lengths.begin();
            maxL = *lengths.rbegin();
            avg = (int64_t)((double)total / (double)lengths.size());
        }
        int64_t running = 0, count = 0, l50 = 0, n50 = 0;
        for (auto j = lengths.rbegin(); j != lengths.rend(); ++j) {
            running += *j;
            ++count;
            if (l50 == 0 && running >= total / 2) {
                n50 = *j;
                l50 = count;
            }
            if (count == (int64_t)(lengths.size() / 2)) med = *j;
        }
        cout << g->name() << ", " << total << ", " << lengths.size() << ", " << minL << ", " << maxL << ", " << avg << ", "
             << med << ", " << n50 << ", " << l50 << endl;
    }
}

/* halStats --coverage, through hal coverage --columns: rows for the genomes that share a
 * column with G, in tree order */
void coverage(const Alignment &aln, const Genome *ref, int64_t threads) {
    vector<const Genome *> rows;
    for (const Genome *g : preorder(aln))
        if (g->children().empty() || g == ref) rows.push_back(g);
    CoverageOptions o;
    o.columns = true;
    o.threads = threads;
    CoverageCounts c = countCoverage(aln, ref, rows, o);
    size_t depth = 0;
    for (auto &h : c.whole) depth = max(depth, h.second.size());
    cout << "Genome";
    for (size_t i = 0; i < depth; i++) cout << ", sitesCovered" << i + 1 << "Times";
    cout << endl;
    for (const Genome *g : rows) {
        const CoverageHist &h = c.whole[g];
        if (h.empty()) continue;
        cout << g->name();
        for (size_t i = 0; i < depth; i++) cout << ", " << (i < h.size() ? h[i] : 0);
        cout << endl;
    }
}

/* halStats --allCoverage: --coverage of each leaf, by the leaves */
void allCoverage(const Alignment &aln, int64_t threads) {
    vector<const Genome *> leaves;
    for (const Genome *g : preorder(aln))
        if (g->children().empty()) leaves.push_back(g);
    CoverageOptions o;
    o.columns = true;
    o.threads = threads;
    vector<CoverageCounts> c;
    size_t depth = 0;
    for (const Genome *to : leaves) {
        c.push_back(countCoverage(aln, to, leaves, o));
        for (auto &h : c.back().whole) depth = max(depth, h.second.size());
    }
    cout << "FromGenome, ToGenome";
    for (size_t i = 0; i < depth; i++) cout << ", sitesCovered" << i + 1 << "Times";
    cout << endl;
    for (size_t t = 0; t < leaves.size(); t++)
        for (const Genome *from : leaves) {
            const CoverageHist &h = c[t].whole[from];
            if (h.empty()) continue;
            cout << from->name() << ", " << leaves[t]->name();
            for (size_t i = 0; i < depth; i++) cout << ", " << (i < h.size() ? h[i] : 0);
            cout << endl;
        }
}

/* halStats --percentID: in each of G's columns (hal maf's, a column per base of G) where
 * G's base is not N and G has no other copy, each genome with exactly one base that is
 * not N counts a site, and an identity if its base is G's (case aside). */
void percentID(const Alignment &aln, const Genome *ref, int64_t threads) {
    WalkOptions wo;
    { TreeWalk check(aln, ref, wo); }
    const vector<const Genome *> genomes = preorder(aln);
    map<const Genome *, size_t> index;
    for (size_t i = 0; i < genomes.size(); i++) index[genomes[i]] = i;
    vector<RefInterval> whole;
    for (uint32_t s = 0; s < ref->numSequences(); s++) whole.push_back(RefInterval{s, 0, ref->sequenceLength(s)});
    const vector<RefInterval> chunks = chunkIntervals(whole, (int64_t)1 << 20);
    struct Counts {
        vector<uint64_t> id, sites;
        vector<char> seen;
    };
    Counts total{vector<uint64_t>(genomes.size()), vector<uint64_t>(genomes.size()), vector<char>(genomes.size())};
    orderedParallel<Counts>(
        chunks.size(), (int)threads,
        [&](size_t k) {
            const uint32_t si = chunks[k].seq;
            const int64_t cs = chunks[k].start, n = chunks[k].end - cs;
            Counts part{vector<uint64_t>(genomes.size()), vector<uint64_t>(genomes.size()), vector<char>(genomes.size())};
            TreeWalk walk(aln, ref, wo);
            DnaReader dna(aln);
            PieceMap pieces;
            walk.lift(si, {{cs, cs + n}}, pieces);
            string r, t;
            dna.fetch(ref, si, cs, cs + n, r, true);
            /* per position of the chunk: the genome's bases there that are not N (at most
             * 2 counted) and whether one is r's, where r is not N */
            vector<uint8_t> cnt((size_t)n), same((size_t)n), refCnt, refSame;
            auto countBases = [&](const Genome *g) {
                fill_n(cnt.begin(), n, 0);
                fill_n(same.begin(), n, 0);
                if (g == ref)
                    for (int64_t i = 0; i < n; i++) cnt[(size_t)i] = same[(size_t)i] = r[(size_t)i] != 'N';
                auto it = pieces.find(g);
                if (it == pieces.end()) return;
                for (const LiftPiece &p : it->second) {
                    dna.fetch(g, p.tgtSeq, p.tgtStart, p.tgtStart + p.length, t, true);
                    if (p.reversed) reverseComplement(t);
                    for (int64_t j = 0; j < p.length; j++) {
                        size_t i = (size_t)(p.srcStart - cs + j);
                        char b = t[(size_t)j];
                        if (b == 'N' || r[i] == 'N') continue;
                        if (cnt[i] < 2) cnt[i]++;
                        if (b == r[i]) same[i] = 1;
                    }
                }
            };
            countBases(ref);   /* G's own base, and its other copies */
            refCnt = cnt;
            refSame = same;
            for (const Genome *g : genomes) {
                if (g != ref) {
                    countBases(g);
                } else {
                    cnt = refCnt;
                    same = refSame;
                }
                const size_t gi = index[g];
                for (int64_t i = 0; i < n; i++) {
                    if (refCnt[(size_t)i] != 1 || !cnt[(size_t)i]) continue;   /* r is N, or G has two copies, or g none */
                    part.seen[gi] = 1;
                    if (cnt[(size_t)i] == 1) {
                        part.sites[gi]++;
                        part.id[gi] += same[(size_t)i];
                    }
                }
                dna.recycle();
            }
            return part;
        },
        [&](size_t, Counts &part) {
            for (size_t i = 0; i < genomes.size(); i++) {
                total.id[i] += part.id[i];
                total.sites[i] += part.sites[i];
                total.seen[i] |= part.seen[i];
            }
        });
    cout << "Genome, % ID, numID, numSites" << endl;
    for (size_t i = 0; i < genomes.size(); i++)
        if (total.seen[i])
            cout << genomes[i]->name() << ", " << (double)total.id[i] / total.sites[i] << ", " << total.id[i] << ", " << total.sites[i]
                 << endl;
}
}

int main_stats(int argc, char **argv) {
    return runCommand("stats", [&]() {
        enum {
            GENOMES = 1000, TREE, ROOT, CHILDREN, PARENT, BRANCH_LENGTH, BRANCHES, SPAN, SPAN_ROOT, SEQUENCES, SEQUENCE_STATS,
            CHROM_SIZES, BED_SEQUENCES, RUNS, BASE_COMP, GENOME_META, META, ASSEMBLY, NUM_SEGMENTS, TOP_SEGMENTS,
            BOTTOM_SEGMENTS, PERCENT_ID, COVERAGE, ALL_COVERAGE, THREADS
        };
        static const option longOpts[] = {{"genomes", no_argument, nullptr, GENOMES},
                                          {"tree", no_argument, nullptr, TREE},
                                          {"root", no_argument, nullptr, ROOT},
                                          {"children", required_argument, nullptr, CHILDREN},
                                          {"parent", required_argument, nullptr, PARENT},
                                          {"branchLength", required_argument, nullptr, BRANCH_LENGTH},
                                          {"branches", no_argument, nullptr, BRANCHES},
                                          {"span", required_argument, nullptr, SPAN},
                                          {"spanRoot", required_argument, nullptr, SPAN_ROOT},
                                          {"sequences", required_argument, nullptr, SEQUENCES},
                                          {"sequenceStats", required_argument, nullptr, SEQUENCE_STATS},
                                          {"chromSizes", required_argument, nullptr, CHROM_SIZES},
                                          {"bedSequences", required_argument, nullptr, BED_SEQUENCES},
                                          {"runs", required_argument, nullptr, RUNS},
                                          {"baseComp", required_argument, nullptr, BASE_COMP},
                                          {"genomeMetaData", required_argument, nullptr, GENOME_META},
                                          {"metaData", no_argument, nullptr, META},
                                          {"assembly", no_argument, nullptr, ASSEMBLY},
                                          {"numSegments", required_argument, nullptr, NUM_SEGMENTS},
                                          {"topSegments", required_argument, nullptr, TOP_SEGMENTS},
                                          {"bottomSegments", required_argument, nullptr, BOTTOM_SEGMENTS},
                                          {"percentID", required_argument, nullptr, PERCENT_ID},
                                          {"coverage", required_argument, nullptr, COVERAGE},
                                          {"allCoverage", no_argument, nullptr, ALL_COVERAGE},
                                          {"threads", required_argument, nullptr, THREADS},
                                          {"help", no_argument, nullptr, 'h'},
                                          {nullptr, 0, nullptr, 0}};
        int what = 0, c;
        int64_t threads = 1;
        string arg;
        while ((c = getopt_long(argc, argv, "h", longOpts, nullptr)) != -1) {
            if (c == 'h') {
                cout << STATS_USAGE;
                return 0;
            }
            if (c < GENOMES) throw CliError("bad option");
            if (c == NUM_SEGMENTS || c == TOP_SEGMENTS || c == BOTTOM_SEGMENTS)
                throw CliError("format 3 has no segments: see --runs, and the runs in the summary and --sequenceStats");
            if (c == THREADS) {
                threads = parseInt("threads", optarg);
                if (threads < 1) throw CliError("--threads must be positive");
                continue;
            }
            if (what) throw CliError("the options are exclusive: give at most one");
            what = c;
            if (optarg) arg = optarg;
        }
        if (argc - optind != 1) throw CliError("expected 1 argument, got " + to_string(argc - optind));
        Alignment aln(argv[optind]);
        switch (what) {
        case 0: summary(aln); break;
        case COVERAGE: coverage(aln, need(aln, arg), threads); break;
        case ALL_COVERAGE: allCoverage(aln, threads); break;
        case PERCENT_ID: percentID(aln, need(aln, arg), threads); break;
        case GENOMES: {
            vector<const Genome *> gs = preorder(aln);
            for (size_t i = 0; i < gs.size(); i++) cout << gs[i]->name() << (i + 1 < gs.size() ? " " : "");
            cout << endl;
            break;
        }
        case TREE: cout << aln.manifest().newick << endl; break;
        case ROOT: cout << aln.root()->name() << endl; break;
        case CHILDREN: {
            const vector<const Genome *> &ch = need(aln, arg)->children();
            for (size_t i = 0; i < ch.size(); i++) cout << ch[i]->name() << (i + 1 < ch.size() ? " " : "");
            cout << endl;
            break;
        }
        case PARENT: {
            const Genome *g = need(aln, arg);
            if (g->parent()) cout << g->parent()->name() << endl;
            break;
        }
        case BRANCH_LENGTH: {
            const Genome *g = need(aln, arg);
            if (g->parent()) cout << aln.manifest().find(g->name())->branchLength << endl;
            break;
        }
        case BRANCHES: {
            bool first = true;
            for (const Genome *g : preorder(aln)) {
                if (!g->parent()) continue;
                cout << (first ? "" : " ") << g->name();
                first = false;
            }
            cout << endl;
            break;
        }
        case SPAN: span(aln, split(arg, ','), false); break;
        case SPAN_ROOT: span(aln, split(arg, ','), true); break;
        case SEQUENCES: {
            const Genome *g = need(aln, arg);
            for (uint32_t i = 0; i < g->numSequences(); i++) cout << (i ? "," : "") << g->sequenceName(i);
            cout << endl;
            break;
        }
        case SEQUENCE_STATS: {
            const Genome *g = need(aln, arg);
            vector<uint64_t> runs, bases;
            runsBySequence(g, runs, bases);
            if (g->numSequences() > 0) cout << "SequenceName, Length, NumRuns, AlignedToParent" << endl;
            for (uint32_t i = 0; i < g->numSequences(); i++)
                cout << g->sequenceName(i) << ", " << g->sequenceLength(i) << ", " << runs[i] << ", " << bases[i] << "\n";
            cout << endl;
            break;
        }
        case CHROM_SIZES: {
            const Genome *g = need(aln, arg);
            for (uint32_t i = 0; i < g->numSequences(); i++) cout << g->sequenceName(i) << '\t' << g->sequenceLength(i) << '\n';
            break;
        }
        case BED_SEQUENCES: {
            const Genome *g = need(aln, arg);
            for (uint32_t i = 0; i < g->numSequences(); i++)
                cout << g->sequenceName(i) << "\t" << 0 << "\t" << g->sequenceLength(i) << "\n";
            break;
        }
        case RUNS: {
            const Genome *g = need(aln, arg);
            lmap_file *f = g->hgn();
            for (uint32_t i = 0; i < g->numSequences(); i++)
                forEachRun(g, i, [&](const lmap_hit &h) {
                    cout << g->sequenceName(i) << '\t' << h.a << '\t' << h.a + h.len << '\t'
                         << lmap_member_at(f, 1, h.b_member)->name << ':' << h.b << "\t0\t" << (h.strand ? '-' : '+')
                         << '\n';
                });
            break;
        }
        case BASE_COMP: baseComp(aln, arg); break;
        case GENOME_META: {
            lmap_file *f = need(aln, arg)->hgn();
            const string prefix = "hal.meta.";
            for (uint32_t i = 0; i < lmap_meta_count(f); i++) {
                const char *k, *v;
                if (lmap_meta_at(f, i, &k, &v) == 0 && !strncmp(k, prefix.c_str(), prefix.size()))
                    cout << k + prefix.size() << '\t' << v << '\n';
            }
            break;
        }
        case META:
            for (const auto &kv : aln.manifest().meta) cout << kv.first << '\t' << kv.second << '\n';
            break;
        case ASSEMBLY: assembly(aln); break;
        }
        cout.flush();
        if (!cout) throw runtime_error("write failed");
        return 0;
    });
}
}
