/*
 * hal merge: stitch small alignments (fragments -- e.g. one per Cactus subproblem) whose
 * trees meet in shared genomes into one alignment (see merge, hal3/hal3Writer.h); or,
 * with --union, join alignments of one tree that hold different sequences of its genomes
 * (see unionAlignments, hal3Update.h).
 */
#include "hal3/hal3Writer.h"
#include "hal3Cli.h"
#include "hal3Manifest.h"
#include "hal3Store.h"
#include "hal3Update.h"

#include <cstdlib>
#include <getopt.h>
#include <iostream>
#include <map>
#include <string>
#include <vector>

using namespace std;

namespace hal3 {

static const char *MERGE_USAGE =
    "usage: hal merge [options] <out.hal> <fragment>...\n"
    "Stitch alignments whose trees meet in shared genomes -- a fragment's root a leaf of\n"
    "another's, as a Cactus subproblem's ancestor is a leaf of its parent's -- into one.  A\n"
    "genome in several fragments takes its genome file from the one where it has a parent,\n"
    "its DNA from the one where it is the root; its DNA must agree between them.  Each file\n"
    "is copied once, checked against its fragment's manifest, and the result is validated;\n"
    "on any problem nothing is written.\n"
    "options:\n"
    "  --directory        write out.hal as a directory (files hard-linked from directory\n"
    "                     fragments where possible)\n"
    "  --meta KEY=VALUE   set alignment metadata (after the fragments', which may disagree\n"
    "                     on KEY; repeatable)\n"
    "  --noDnaCheck       do not require a genome's DNA to agree between fragments\n"
    "  --checksums        also check every file's CRC-32 in the result\n"
    "  --tree NEWICK      the tree the result must be (same genomes and parents): its branch\n"
    "                     lengths and order of children, not the fragments'\n"
    "  --union            instead, join alignments of the same tree that hold different\n"
    "                     sequences of its genomes, as Minigraph-Cactus's chromosomes do\n"
    "                     (halMergeChroms): each genome gets every input's sequences in\n"
    "                     turn, in input order.  The roots must have the same name, and a\n"
    "                     genome the same parent wherever it is.  A genome with children\n"
    "                     has its sequences renamed NAME_i, i the input's place from 0;\n"
    "                     any other genome's must not repeat.  Branch lengths, and a\n"
    "                     genome's and the alignment's metadata, are the first input's\n"
    "                     that has them, less keys that differ between inputs.  Every\n"
    "                     genome's files are written anew\n"
    "  --exclude G[,G..]  with --union: leave out these leaves (e.g. _MINIGRAPH_)\n"
    "  --threads N        with --union: write N genomes at once [1]\n"
    "  -h, --help\n";

int main_merge(int argc, char **argv) {
    return runCommand("merge", [&]() {
        api::MergeOptions o;
        map<string, string> meta;
        bool unionMode = false;
        UnionOptions uo;
        bool sawTree = false, sawNoDnaCheck = false, sawChecksums = false, sawUnionOnly = false;
        enum { DIRECTORY = 1000, META, NO_DNA_CHECK, CHECKSUMS, TREE, UNION, EXCLUDE, THREADS };
        static const option longOpts[] = {{"directory", no_argument, nullptr, DIRECTORY},
                                          {"meta", required_argument, nullptr, META},
                                          {"noDnaCheck", no_argument, nullptr, NO_DNA_CHECK},
                                          {"checksums", no_argument, nullptr, CHECKSUMS},
                                          {"tree", required_argument, nullptr, TREE},
                                          {"union", no_argument, nullptr, UNION},
                                          {"exclude", required_argument, nullptr, EXCLUDE},
                                          {"threads", required_argument, nullptr, THREADS},
                                          {"help", no_argument, nullptr, 'h'},
                                          {nullptr, 0, nullptr, 0}};
        int c;
        while ((c = getopt_long(argc, argv, "h", longOpts, nullptr)) != -1) {
            switch (c) {
            case UNION: unionMode = true; break;
            case EXCLUDE: {
                sawUnionOnly = true;
                string s = optarg;
                for (size_t a = 0; a <= s.size();) {
                    size_t b = s.find(',', a);
                    if (b == string::npos) b = s.size();
                    if (b > a) uo.exclude.push_back(s.substr(a, b - a));
                    a = b + 1;
                }
                break;
            }
            case THREADS: {
                sawUnionOnly = true;
                char *end;
                long n = strtol(optarg, &end, 10);
                if (*end || n < 1 || n > 4096) throw CliError(string("--threads needs a number from 1 to 4096, got ") + optarg);
                uo.threads = (int)n;
                break;
            }
            case DIRECTORY: o.pack = false; break;
            case META: {
                string kv = optarg;
                size_t eq = kv.find('=');
                if (eq == string::npos || eq == 0) throw CliError("--meta needs KEY=VALUE, got " + kv);
                meta[kv.substr(0, eq)] = kv.substr(eq + 1);
                break;
            }
            case NO_DNA_CHECK: o.checkDna = false; sawNoDnaCheck = true; break;
            case CHECKSUMS: o.checksums = true; sawChecksums = true; break;
            case TREE: o.tree = optarg; sawTree = true; break;
            case 'h': cout << MERGE_USAGE; return 0;
            default: throw CliError("bad option");
            }
        }
        if (argc - optind < 2) throw CliError("expected an output and at least one fragment");
        string out = argv[optind];
        vector<string> fragments(argv + optind + 1, argv + argc);
        if (unionMode) {
            if (sawTree || sawNoDnaCheck || sawChecksums) throw CliError("--union cannot be combined with --tree, --noDnaCheck or --checksums");
            uo.meta = meta;
            uo.directory = !o.pack;
            for (const string &line : unionAlignments(fragments, out, uo)) cerr << "hal merge: " << line << endl;
            return 0;
        }
        if (sawUnionOnly) throw CliError("--exclude and --threads go with --union");
        api::merge(fragments, out, meta, o);
        Manifest m = Manifest::parse(Store::open(out)->read(MANIFEST_NAME), out);
        cerr << "hal merge: " << out << ": " << m.genomes.size() << " genomes from " << fragments.size() << " fragments" << endl;
        return 0;
    });
}
}
