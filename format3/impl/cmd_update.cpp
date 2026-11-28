/*
 * hal update: change an alignment's genomes -- split, join, subset, replace, rename --
 * from alignments that exist, and its metadata (see hal3Update.h).
 */
#include "hal3Cli.h"
#include "hal3Update.h"

#include <fstream>
#include <getopt.h>
#include <iostream>
#include <set>
#include <sstream>

using namespace std;

namespace hal3 {

static const char *UPDATE_USAGE =
    "usage: hal update [options] <in.hal> <out.hal>\n"
    "       hal update --inPlace [options] <in.hal>\n"
    "Change an alignment's genomes, using alignments that exist: split, join, subset, replace,\n"
    "rename; and set metadata.  The operations apply in the order given; the result must be\n"
    "a valid alignment (one root; each genome's file mapping it to its parent's sequences)\n"
    "or nothing is written.  A genome's file is rewritten only when its name, its parent's\n"
    "name, its branch or its metadata changes; the rest are copied untouched.  By default a\n"
    "new alignment is written and the input left alone.\n"
    "operations:\n"
    "  --remove G[,G...]      remove genomes.  A genome's children must go too, or be grafted\n"
    "                         or replaced below a parent that stays, in the same update\n"
    "  --prune G              remove G and everything below it\n"
    "  --extract G            keep only the subtree of G, which becomes the root (split)\n"
    "  --keep G[,G...]        keep only these genomes and the ancestors connecting them,\n"
    "                         rooted at their common ancestor (subset)\n"
    "  --graft DONOR          add alignment DONOR, whose root must be a genome here, below it\n"
    "                         (join)\n"
    "  --replace DONOR:G[,G...]  take these genomes' files (and parent and branch length)\n"
    "                         from alignment DONOR\n"
    "  --rename OLD=NEW       rename a genome\n"
    "  --branchLength G=X     set the length of the branch above G\n"
    "  --removeDupes G        keep, of the branch above G, only the canonical copy of each\n"
    "                         parent base (the copy with the smallest coordinate in G); the\n"
    "                         other copies' bases become unaligned, as halRemoveDupes does\n"
    "                         for Minigraph-Cactus's reference (so its path is acyclic)\n"
    "  --meta KEY=VALUE       set the alignment's metadata KEY (halSetMetadata)\n"
    "  --unsetMeta KEY        remove the alignment's metadata KEY\n"
    "  --genomeMeta G:KEY=VALUE  set G's metadata KEY (halSetMetadata --genome); G's file\n"
    "                         is rewritten\n"
    "  --unsetGenomeMeta G:KEY  remove G's metadata KEY\n"
    "  --renameSequences G:FILE  rename G's sequences as FILE says, a line OLD<tab>NEW each\n"
    "                         (halRenameSequences' file), all at once (so names may be\n"
    "                         swapped).  G's file, its children's, its .2bit and its\n"
    "                         likelihoods are rewritten with the new names\n"
    "  --renameSequence G:OLD=NEW  rename one of G's sequences\n"
    "options:\n"
    "  --inPlace              change in.hal itself, as one crash-safe transaction whose\n"
    "                         cost is the new data, not the file.  In the directory form a\n"
    "                         rewritten file can take a new name (genomes/G~2.hgn), so that\n"
    "                         the old one stays whole until the new manifest replaces the old\n"
    "  --directory            write out.hal as a directory\n"
    "  --dryRun               check the result and say what would change; write nothing\n"
    "  -h, --help\n";

namespace {
vector<string> commas(const string &s) {
    vector<string> v;
    stringstream ss(s);
    string t;
    while (getline(ss, t, ','))
        if (!t.empty()) v.push_back(t);
    return v;
}
pair<string, string> split(const string &s, char sep, const char *what) {
    size_t k = s.rfind(sep);
    if (k == string::npos || k == 0 || k + 1 == s.size()) throw CliError(string(what) + " needs A" + sep + "B, not " + s);
    return {s.substr(0, k), s.substr(k + 1)};
}
/* at the first sep; B may be empty when emptyB (a metadata value) */
pair<string, string> splitFirst(const string &s, char sep, const char *what, bool emptyB = false) {
    size_t k = s.find(sep);
    if (k == string::npos || k == 0 || (k + 1 == s.size() && !emptyB))
        throw CliError(string(what) + " needs A" + sep + "B, not " + s);
    return {s.substr(0, k), s.substr(k + 1)};
}
}

int main_update(int argc, char **argv) {
    return runCommand("update", [&]() {
        enum {
            REMOVE = 1000, PRUNE, EXTRACT, KEEP, GRAFT, REPLACE, RENAME, BRANCH_LENGTH, REMOVE_DUPES, META, UNSET_META, GENOME_META,
            UNSET_GENOME_META, RENAME_SEQUENCES, RENAME_SEQUENCE, IN_PLACE, DIRECTORY, DRY_RUN
        };
        static const option longOpts[] = {{"remove", required_argument, nullptr, REMOVE},
                                          {"prune", required_argument, nullptr, PRUNE},
                                          {"extract", required_argument, nullptr, EXTRACT},
                                          {"keep", required_argument, nullptr, KEEP},
                                          {"graft", required_argument, nullptr, GRAFT},
                                          {"replace", required_argument, nullptr, REPLACE},
                                          {"rename", required_argument, nullptr, RENAME},
                                          {"branchLength", required_argument, nullptr, BRANCH_LENGTH},
                                          {"removeDupes", required_argument, nullptr, REMOVE_DUPES},
                                          {"meta", required_argument, nullptr, META},
                                          {"unsetMeta", required_argument, nullptr, UNSET_META},
                                          {"genomeMeta", required_argument, nullptr, GENOME_META},
                                          {"unsetGenomeMeta", required_argument, nullptr, UNSET_GENOME_META},
                                          {"renameSequences", required_argument, nullptr, RENAME_SEQUENCES},
                                          {"renameSequence", required_argument, nullptr, RENAME_SEQUENCE},
                                          {"inPlace", no_argument, nullptr, IN_PLACE},
                                          {"directory", no_argument, nullptr, DIRECTORY},
                                          {"dryRun", no_argument, nullptr, DRY_RUN},
                                          {"help", no_argument, nullptr, 'h'},
                                          {nullptr, 0, nullptr, 0}};
        vector<pair<int, string>> ops;
        bool inPlace = false, directory = false, dryRun = false;
        int c;
        while ((c = getopt_long(argc, argv, "h", longOpts, nullptr)) != -1) {
            switch (c) {
            case IN_PLACE: inPlace = true; break;
            case DIRECTORY: directory = true; break;
            case DRY_RUN: dryRun = true; break;
            case 'h': cout << UPDATE_USAGE; return 0;
            default:
                if (c < REMOVE || c > RENAME_SEQUENCE) throw CliError("bad option");
                ops.push_back({c, optarg});
            }
        }
        int want = inPlace || dryRun ? 1 : 2;
        if (argc - optind != want && !(dryRun && argc - optind == 2))
            throw CliError("expected " + to_string(want) + " argument" + (want > 1 ? "s" : "") + ", got " + to_string(argc - optind));
        if (inPlace && directory) throw CliError("--inPlace changes the input in its own form; --directory is for new output");
        if (ops.empty()) throw CliError("no operations given");
        Update u(argv[optind]);
        for (auto &op : ops) {
            switch (op.first) {
            case REMOVE: u.remove(commas(op.second)); break;
            case PRUNE: u.prune(op.second); break;
            case EXTRACT: u.extract(op.second); break;
            case KEEP: u.keep(commas(op.second)); break;
            case GRAFT: u.graft(op.second); break;
            case REPLACE: {
                auto dg = split(op.second, ':', "--replace");
                u.replace(dg.first, commas(dg.second));
                break;
            }
            case RENAME: {
                auto ft = split(op.second, '=', "--rename");
                u.rename(ft.first, ft.second);
                break;
            }
            case BRANCH_LENGTH: {
                auto gl = split(op.second, '=', "--branchLength");
                u.setBranchLength(gl.first, parseDouble("branchLength", gl.second.c_str()));
                break;
            }
            case REMOVE_DUPES: u.removeDupes(op.second); break;
            case META: {
                auto kv = splitFirst(op.second, '=', "--meta", true);
                u.setMeta(kv.first, kv.second);
                break;
            }
            case UNSET_META: u.unsetMeta(op.second); break;
            case GENOME_META: {
                auto gk = splitFirst(op.second, ':', "--genomeMeta");
                auto kv = splitFirst(gk.second, '=', "--genomeMeta", true);
                u.setGenomeMeta(gk.first, kv.first, kv.second);
                break;
            }
            case UNSET_GENOME_META: {
                auto gk = splitFirst(op.second, ':', "--unsetGenomeMeta");
                u.unsetGenomeMeta(gk.first, gk.second);
                break;
            }
            case RENAME_SEQUENCES: {
                auto gf = splitFirst(op.second, ':', "--renameSequences");
                ifstream in(gf.second);
                if (!in) throw runtime_error("cannot read " + gf.second);
                vector<pair<string, string>> renames;
                set<string> olds, news;
                string line;
                for (size_t n = 1; getline(in, line); n++) {
                    if (!line.empty() && line.back() == '\r') line.pop_back();   /* a CRLF file */
                    if (line.empty()) continue;
                    size_t tab = line.find('\t');
                    if (tab == string::npos || tab == 0 || tab + 1 == line.size() || line.find('\t', tab + 1) != string::npos)
                        throw runtime_error(gf.second + " line " + to_string(n) + ": not OLD<tab>NEW");
                    renames.push_back({line.substr(0, tab), line.substr(tab + 1)});
                    if (!olds.insert(renames.back().first).second) throw runtime_error(gf.second + ": " + renames.back().first + " is renamed twice");
                    if (!news.insert(renames.back().second).second) throw runtime_error(gf.second + ": " + renames.back().second + " is a new name twice");
                }
                u.renameSequences(gf.first, renames);
                break;
            }
            case RENAME_SEQUENCE: {
                auto gs = splitFirst(op.second, ':', "--renameSequence");
                auto on = splitFirst(gs.second, '=', "--renameSequence");
                u.renameSequences(gs.first, {on});
                break;
            }
            }
        }
        if (dryRun) {
            vector<string> p = u.check();
            for (const string &l : u.log()) cerr << "hal update: " << l << endl;
            if (p.empty()) {
                cerr << "hal update: the result is a valid alignment (nothing written)" << endl;
                return 0;
            }
            for (const string &x : p) cerr << "hal update: problem: " << x << endl;
            return 1;
        }
        if (inPlace) u.writeInPlace();
        else u.write(argv[optind + 1], directory);
        for (const string &l : u.log()) cerr << "hal update: " << l << endl;
        return 0;
    });
}
}
