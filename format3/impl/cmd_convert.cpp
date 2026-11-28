/*
 * hal convert: a HAL (HDF5 or mmap) alignment to HAL format 3, as a single file (a pack)
 * or, with --directory, a directory; or back, a format 3 alignment to HAL.  The one
 * command that needs HDF5, and so libHal.
 *
 * Genomes are independent -- each reads only itself and its parent -- so they convert
 * in parallel, in worker processes (HDF5 is not thread-safe), each opening the input
 * itself.  The manifest is written last, so an interrupted run leaves no manifest and
 * is not mistaken for a finished alignment.
 */
#include "hal.h"
#include "hal3Alignment.h"
#include "hal3Cli.h"
#include "hal3Convert.h"
#include "hal3Manifest.h"
#include "hal3Segments.h"
#include "hal3Store.h"

#include <algorithm>
#include <cerrno>
#include <cstring>
#include <getopt.h>
#include <iostream>
#include <map>
#include <sys/stat.h>
#include <sys/wait.h>
#include <unistd.h>

using namespace std;
using namespace hal;

static const char *CONVERT_USAGE =
    "usage: hal convert [options] <in.hal> <out.hal>\n"
    "Convert a HAL (HDF5 or mmap) alignment to format 3: a directory holding a manifest, and per\n"
    "genome a .hgn genome file (its branch to the parent) and a .2bit of its DNA -- written as\n"
    "one file, or with --directory as a directory.  out.hal must not exist.  Every genome is\n"
    "checked against the input afterwards.\n"
    "Given a format 3 alignment, convert it back to HAL (--format, default hdf5), for tools\n"
    "that read only HAL: each genome with children gets the bottom segments of its children's\n"
    "branches together, each child top segments on them, and copies of a parent base a\n"
    "paralogy ring whose canonical copy is the one with the smallest child coordinate (the\n"
    "rule format 3 reads HAL's by).  Segment boundaries are where runs end, so they can differ\n"
    "from the HAL an alignment came from; the bases aligned are the same.  Likelihoods are\n"
    "not carried.  Then checked as the other way.\n"
    "options:\n"
    "  --threads N          genomes to convert at once, in worker processes (default 1; to\n"
    "                       format 3 only, as are the --chunk options)\n"
    "  --check N            random bases per genome to check against the input (default 10000;\n"
    "                       0: none)\n"
    "  --checkOnly          convert nothing: check the existing out.hal (either form) against\n"
    "                       in.hal\n"
    "  --directory          write the directory form (out.hal/manifest, out.hal/genomes/)\n"
    "  --chunkRuns N        at most N runs per chunk (default 8192)\n"
    "  --chunkParentSpan N  at most N bases of parent sequence per chunk (default 1000000)\n"
    "  --noDna              do not write (or check) DNA: no .2bit files, or to HAL, no DNA\n"
    "  --format F           to HAL: hdf5 or mmap (default hdf5)\n"
    "  -h, --help\n";

static void mkdirOrDie(const string &path) {
    if (mkdir(path.c_str(), 0777) != 0 && errno != EEXIST)
        throw hal_exception("cannot create " + path + ": " + strerror(errno));
}

/* Preorder from the root: the manifest's order, parents before children. */
static void preorder(const Alignment *aln, const string &name, vector<string> &out) {
    out.push_back(name);
    for (const string &c : aln->getChildNames(name)) preorder(aln, c, out);
}

static void removeTree(const string &dir, const hal3::Manifest &m) {
    for (const hal3::GenomeEntry &e : m.genomes) {
        unlink((dir + "/" + e.hgnPath).c_str());
        if (!e.dnaPath.empty()) unlink((dir + "/" + e.dnaPath).c_str());
    }
    unlink((dir + "/" + hal3::MANIFEST_NAME).c_str());
    rmdir((dir + "/genomes").c_str());
    rmdir(dir.c_str());
}

/* A format 3 alignment written as HAL (see the usage), to outPath.  Genomes in the roster's
 * order, parents first: each one's top segments were made with its parent's bottom
 * segments.  withDna false: no genome gets DNA. */
static void convertBack(const string &inPath, const string &outPath, const string &format, bool withDna) {
    hal3::Alignment in(inPath);
    const hal3::Manifest &m = in.manifest();
    for (const hal3::GenomeEntry &e : m.genomes)
        for (const hal3::MemberRef &mr : e.members)
            cerr << "hal convert: " << e.name << "'s " << mr.role << " member is not carried to HAL" << endl;
    AlignmentPtr out(openHalAlignment(outPath, nullptr, CREATE_ACCESS, format));
    if (!m.meta.empty()) {
        try {
            for (const auto &kv : m.meta) out->getMetaData()->set(kv.first, kv.second);
        } catch (hal_exception &) {
            cerr << "hal convert: the " << format << " backend keeps no alignment metadata: not carried" << endl;
        }
    }
    for (const hal3::GenomeEntry &e : m.genomes) {
        if (e.parent.empty()) out->addRootGenome(e.name);
        else out->addLeafGenome(e.name, e.parent, e.branchLength);
    }
    map<const hal3::Genome *, hal3::TopSegments> pending;   /* children's tops, until their turn */
    string dna;
    for (const hal3::GenomeEntry &e : m.genomes) {
        const hal3::Genome *g = in.genome(e.name);
        hal3::TopSegments tops;
        auto pt = pending.find(g);
        if (pt != pending.end()) {
            tops = move(pt->second);
            pending.erase(pt);
        }
        hal3::BottomSegments bottoms;
        vector<hal3::TopSegments> kids;
        if (!g->children().empty()) hal3::branchSegments(g, bottoms, kids);
        vector<Sequence::Info> dims;
        for (uint32_t i = 0; i < g->numSequences(); i++)
            dims.push_back(Sequence::Info(g->sequenceName(i), (hal_size_t)g->sequenceLength(i), g->parent() ? tops.perSequence.at(i) : 0,
                                          g->children().empty() ? 0 : bottoms.perSequence.at(i)));
        Genome *h = out->openGenome(e.name);
        if (!h) throw hal_exception("cannot open genome " + e.name + " of " + outPath);
        const bool dnaToo = withDna && !e.dnaPath.empty();
        h->setDimensions(dims, dnaToo);
        if (tops.size()) {
            TopSegmentIteratorPtr ti = h->getTopSegmentIterator();
            for (size_t k = 0; k < tops.size(); k++, ti->toRight()) {
                TopSegment *t = ti->getTopSegment();
                t->setCoordinates(tops.start[k], (hal_size_t)tops.length[k]);
                t->setParentIndex(tops.parent[k] < 0 ? NULL_INDEX : tops.parent[k]);
                t->setParentReversed(tops.reversed[k] != 0);
                t->setNextParalogyIndex(tops.nextParalogy[k] < 0 ? NULL_INDEX : tops.nextParalogy[k]);
                t->setBottomParseIndex(NULL_INDEX);
            }
        }
        if (bottoms.size()) {
            BottomSegmentIteratorPtr bi = h->getBottomSegmentIterator();
            for (size_t k = 0; k < bottoms.size(); k++, bi->toRight()) {
                BottomSegment *b = bi->getBottomSegment();
                b->setCoordinates(bottoms.start[k], (hal_size_t)bottoms.length[k]);
                for (size_t c = 0; c < bottoms.child.size(); c++) {
                    b->setChildIndex(c, bottoms.child[c][k] < 0 ? NULL_INDEX : bottoms.child[c][k]);
                    b->setChildReversed(c, bottoms.childReversed[c][k] != 0);
                }
                b->setTopParseIndex(NULL_INDEX);
            }
        }
        h->fixParseInfo();
        if (dnaToo) {
            hal3::DnaReader reader(in);
            for (uint32_t i = 0; i < g->numSequences(); i++) {
                Sequence *s = h->getSequence(g->sequenceName(i));
                const int64_t len = g->sequenceLength(i), step = (int64_t)1 << 24;
                for (int64_t at = 0; at < len; at += step) {
                    const int64_t k = min(step, len - at);
                    reader.fetch(g, i, at, at + k, dna);
                    s->setSubString(dna, (hal_size_t)at, (hal_size_t)k);
                    reader.recycle();
                }
            }
        }
        lmap_file *f = g->hgn();
        for (uint32_t i = 0; i < lmap_meta_count(f); i++) {
            const char *k, *v;
            if (lmap_meta_at(f, i, &k, &v) == 0 && strncmp(k, "hal.meta.", 9) == 0) h->getMetaData()->set(k + 9, v);
        }
        for (size_t c = 0; c < kids.size(); c++) pending[g->children()[c]] = move(kids[c]);
        cout << e.name << "\t" << tops.size() << " top segments, " << bottoms.size() << " bottom segments"
             << (dnaToo ? ", DNA" : "") << endl;
        out->closeGenome(h);
    }
    out->close();
}

static int convert(int argc, char **argv) {
    string inPath, outPath, outDir;
    int threads = 1;
    uint64_t checkSamples = 10000;
    bool checkOnly = false, directory = false, threadsGiven = false, chunksGiven = false;
    string format = "hdf5";
    hal3::ConvertOptions opts;
    {
        enum { THREADS = 1000, CHECK, CHECK_ONLY, CHUNK_RUNS, CHUNK_PARENT_SPAN, NO_DNA, DIRECTORY, FORMAT };
        static const option longOpts[] = {{"threads", required_argument, nullptr, THREADS},
                                          {"check", required_argument, nullptr, CHECK},
                                          {"checkOnly", no_argument, nullptr, CHECK_ONLY},
                                          {"chunkRuns", required_argument, nullptr, CHUNK_RUNS},
                                          {"chunkParentSpan", required_argument, nullptr, CHUNK_PARENT_SPAN},
                                          {"noDna", no_argument, nullptr, NO_DNA},
                                          {"directory", no_argument, nullptr, DIRECTORY},
                                          {"format", required_argument, nullptr, FORMAT},
                                          {"help", no_argument, nullptr, 'h'},
                                          {nullptr, 0, nullptr, 0}};
        int c;
        while ((c = getopt_long(argc, argv, "h", longOpts, nullptr)) != -1) {
            switch (c) {
            case THREADS:
                threads = (int)max<int64_t>(1, hal3::parseInt("threads", optarg));
                threadsGiven = true;
                break;
            case CHECK: checkSamples = (uint64_t)max<int64_t>(0, hal3::parseInt("check", optarg)); break;
            case CHECK_ONLY: checkOnly = true; break;
            case CHUNK_RUNS:
                opts.chunkRuns = (uint32_t)hal3::parseInt("chunkRuns", optarg);
                chunksGiven = true;
                break;
            case CHUNK_PARENT_SPAN:
                opts.chunkParentSpan = (uint64_t)hal3::parseInt("chunkParentSpan", optarg);
                chunksGiven = true;
                break;
            case NO_DNA: opts.dna = false; break;
            case DIRECTORY: directory = true; break;
            case FORMAT:
                format = optarg;
                if (format != "hdf5" && format != "mmap") throw hal3::CliError("--format must be hdf5 or mmap");
                break;
            case 'h': cout << CONVERT_USAGE; return 0;
            default: throw hal3::CliError("bad option");
            }
        }
        if (argc - optind != 2) throw hal3::CliError("expected 2 arguments, got " + to_string(argc - optind));
        inPath = argv[optind];
        outPath = argv[optind + 1];
    }

    /* format 3 to HAL: the input is no HAL file but a format 3 alignment */
    bool toHal = false;
    if (detectHalAlignmentFormat(inPath).empty()) {
        try {
            toHal = hal3::Store::open(inPath)->has(hal3::MANIFEST_NAME);
        } catch (exception &) {
        }
    }
    if (toHal) {
        if (checkOnly || directory) throw hal3::CliError("--checkOnly and --directory are for converting to format 3");
        if (threadsGiven || chunksGiven)
            throw hal3::CliError("--threads, --chunkRuns and --chunkParentSpan are for converting to format 3");
        if (access(outPath.c_str(), F_OK) == 0) throw hal_exception(outPath + " already exists");
        /* written beside out.hal and renamed to it once whole and checked: a failure leaves
         * nothing that looks like a HAL file */
        const string tmp = outPath + ".convert-tmp";
        if (access(tmp.c_str(), F_OK) == 0) throw hal_exception(tmp + " exists (left by an interrupted convert?): remove it first");
        try {
            convertBack(inPath, tmp, format, opts.dna);
            if (checkSamples) {
                AlignmentConstPtr h(openHalAlignment(tmp, nullptr));
                unique_ptr<hal3::Store> store = hal3::Store::open(inPath);
                hal3::Manifest m = hal3::Manifest::parse(store->read(hal3::MANIFEST_NAME), inPath);
                uint64_t bad = 0;
                for (size_t k = 0; k < m.genomes.size(); k++) {
                    const hal3::GenomeEntry &e = m.genomes[k];
                    bad += hal3::checkGenome(h.get(), e.name, *store, e.hgnPath, opts.dna ? e.dnaPath : "", checkSamples, k + 1, cerr);
                }
                if (bad) throw hal_exception("the check against " + inPath + " failed (" + to_string(bad) + " mismatches)");
            }
            if (rename(tmp.c_str(), outPath.c_str()) != 0)
                throw hal_exception("cannot rename " + tmp + " to " + outPath + ": " + strerror(errno));
        } catch (...) {
            unlink(tmp.c_str());
            throw;
        }
        cout << "wrote " << outPath << (checkSamples ? ", checked" : "") << endl;
        return 0;
    }
    if (format != "hdf5") throw hal3::CliError("--format is for converting to HAL");

    {
        /* the genomes are written to a directory -- out.hal itself with --directory, else a
         * working directory beside it that becomes the single file at the end */
        if (!checkOnly && access(outPath.c_str(), F_OK) == 0) throw hal_exception(outPath + " already exists");
        outDir = directory ? outPath : outPath + ".convert-tmp";
        if (!checkOnly && !directory && access(outDir.c_str(), F_OK) == 0)
            throw hal_exception(outDir + " exists (left by an interrupted convert?): remove it first");
        if (checkOnly && !checkSamples) checkSamples = 10000;
        string manifestPath = outDir + "/" + hal3::MANIFEST_NAME;
        string genomesDir = outDir + "/genomes";

        /* the tree, roster and metadata; the input is closed again before forking */
        hal3::Manifest manifest;
        vector<string> names;
        {
            AlignmentConstPtr aln(openHalAlignment(inPath, nullptr));
            manifest.newick = aln->getNewickTree();
            try {
                for (const auto &kv : aln->getMetaData()->getMap()) manifest.meta[kv.first] = kv.second;
            } catch (hal_exception &) {
                /* the mmap backend keeps no alignment metadata */
            }
            preorder(aln.get(), aln->getRootName(), names);
            for (const string &n : names) {
                const Genome *g = aln->openGenomeCheck(n);
                hal3::GenomeEntry e;
                e.name = n;
                e.parent = aln->getParentName(n);
                e.branchLength = e.parent.empty() ? -1 : aln->getBranchLength(e.parent, n);
                e.length = g->getSequenceLength();
                e.numSequences = g->getNumSequences();
                e.hgnPath = "genomes/" + hal3::genomeFileStem(n) + ".hgn";
                if (opts.dna && g->containsDNAArray()) e.dnaPath = "genomes/" + hal3::genomeFileStem(n) + ".2bit";
                manifest.genomes.push_back(e);
                aln->closeGenome(g);
            }
        }
        if (checkOnly) {
            /* the files the alignment to check names (an update in place can rename them) */
            unique_ptr<hal3::Store> os = hal3::Store::open(outPath);
            hal3::Manifest om = hal3::Manifest::parse(os->read(hal3::MANIFEST_NAME), outPath);
            for (hal3::GenomeEntry &e : manifest.genomes)
                for (const hal3::GenomeEntry &o : om.genomes)
                    if (o.name == e.name) {
                        e.hgnPath = o.hgnPath;
                        e.dnaPath = opts.dna ? o.dnaPath : "";
                    }
        } else {
            mkdirOrDie(outDir);
            mkdirOrDie(genomesDir);
        }

        /* largest genomes first, dealt round-robin to the workers */
        vector<size_t> order(names.size());
        for (size_t i = 0; i < order.size(); i++) order[i] = i;
        stable_sort(order.begin(), order.end(),
                    [&](size_t a, size_t b) { return manifest.genomes[a].length > manifest.genomes[b].length; });
        int nw = (int)min<size_t>((size_t)threads, names.size());
        vector<pid_t> pids;
        for (int w = 0; w < nw; w++) {
            cout.flush();
            cerr.flush();
            pid_t pid = fork();
            if (pid < 0) throw hal_exception(string("fork failed: ") + strerror(errno));
            if (pid > 0) {
                pids.push_back(pid);
                continue;
            }
            int rc = 0;
            try {
                AlignmentConstPtr aln(openHalAlignment(inPath, nullptr));
                unique_ptr<hal3::Store> store;
                for (size_t k = (size_t)w; k < order.size(); k += (size_t)nw) {
                    const string &n = names[order[k]];
                    hal3::GenomeConversion c;
                    if (!checkOnly) c = hal3::convertGenome(aln.get(), n, genomesDir, opts);
                    if (checkSamples && !store) store = hal3::Store::open(checkOnly ? outPath : outDir);
                    const hal3::GenomeEntry &ge = manifest.genomes[order[k]];
                    uint64_t bad = checkSamples ? hal3::checkGenome(aln.get(), n, *store, ge.hgnPath, ge.dnaPath, checkSamples, k + 1, cerr) : 0;
                    if (checkOnly) {
                        cout << n << "\t" << (bad ? "CHECK FAILED (" + to_string(bad) + ")" : "checked") << endl;
                        if (bad) rc = 1;
                        continue;
                    }
                    cout << n << "\t" << c.topSegments << " top segments, " << c.alignedSegments << " aligned -> "
                         << c.runs << " runs"
                         << (c.alignedSegments ? " (" + to_string((double)c.alignedSegments / max<uint64_t>(1, c.runs)).substr(0, 4) + "x)" : "")
                         << (c.wroteDna ? ", DNA" : "")
                         << (checkSamples ? (bad ? ", CHECK FAILED (" + to_string(bad) + ")" : ", checked") : "") << endl;
                    if (bad) rc = 1;
                }
            } catch (exception &e) {
                cerr << "hal convert: " << e.what() << endl;
                rc = 1;
            }
            cout.flush();
            _exit(rc);
        }
        bool failed = false;
        for (pid_t p : pids) {
            int status = 0;
            if (waitpid(p, &status, 0) < 0 || !WIFEXITED(status) || WEXITSTATUS(status) != 0) failed = true;
        }
        if (failed) {
            if (!checkOnly) removeTree(outDir, manifest);
            throw hal_exception(checkOnly ? "check failed" : "conversion failed; nothing written");
        }
        if (checkOnly) return 0;

        for (hal3::GenomeEntry &e : manifest.genomes) {
            e.hgnCrc = hal3::fileCrc32(outDir + "/" + e.hgnPath, &e.hgnBytes);
            if (!e.dnaPath.empty()) e.dnaCrc = hal3::fileCrc32(outDir + "/" + e.dnaPath, &e.dnaBytes);
        }
        manifest.write(manifestPath);
        if (!directory) {
            hal3::packAlignment(outDir, outPath);
            removeTree(outDir, manifest);
        }
        cout << "wrote " << outPath << " (" << manifest.genomes.size() << " genomes)" << endl;
    }
    return 0;
}

int hal3::main_convert(int argc, char **argv) {
    return hal3::runCommand("convert", [&]() { return convert(argc, argv); });
}
