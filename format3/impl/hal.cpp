/*
 * hal: the HAL format 3 command line.  `hal <command> [options] <args>`.
 */
#include "hal3Cli.h"

#include <cstring>
#include <iostream>

using namespace std;

namespace {

struct Command {
    const char *name;
    const char *summary;
    int (*main)(int, char **);
};

const Command COMMANDS[] = {
#ifdef HAL3_CONVERT
    {"convert", "convert a HAL (HDF5 or mmap) alignment to format 3", hal3::main_convert},
#endif
    {"validate", "check an alignment's manifest, genome files and DNA", hal3::main_validate},
    {"liftover", "map BED intervals from one genome to another", hal3::main_liftover},
    {"paf", "one genome (or several) aligned to another, through the tree, as PAF", hal3::main_paf},
    {"maf", "export MAF blocks anchored on a reference genome", hal3::main_maf},
    {"wig", "project scores on the universal axis (maf --universal --axisRow) onto a genome", hal3::main_wig},
    {"columns", "universal columns as trees of bases (each base with its parent), as text", hal3::main_columns},
    {"4d", "fourfold degenerate sites of annotated genes, in universal columns, for phyloFit", hal3::main_4d},
    {"fasta", "export genome sequences as FASTA", hal3::main_fasta},
    {"stats", "facts about an alignment: tree, genomes, sequences, runs", hal3::main_stats},
    {"coverage", "how much of a genome each leaf genome covers, and how many times", hal3::main_coverage},
    {"depth", "per base of a genome, how many other genomes align to it (a wig)", hal3::main_depth},
    {"mutations", "per branch: substitutions, indels and breakpoints, exactly, from its runs", hal3::main_mutations},
    {"pack", "write an alignment as a single file (or compact one)", hal3::main_pack},
    {"unpack", "write an alignment as a directory", hal3::main_unpack},
    {"ls", "list an alignment's members", hal3::main_ls},
    {"update", "split, join, subset, replace or rename genomes; set metadata", hal3::main_update},
    {"merge", "stitch alignments that meet in shared genomes into one", hal3::main_merge},
    {"import-c2h", "a Cactus subproblem (.c2h) as an alignment fragment, for hal merge", hal3::main_import},
    {"likelihoods", "per-base likelihoods of the ancestral genomes, bottom up", hal3::main_likelihoods},
    {"posteriors", "ancestral base probabilities given all the data; the most probable bases", hal3::main_posteriors},
};

void usage(ostream &os) {
    os << "usage: hal <command> [options] <args>\n\n"
          "HAL format 3: an alignment is one file (or, unpacked, a directory) holding a manifest\n"
          "and, per genome, a .hgn genome file (its branch to its parent) and a .2bit of its DNA.\n"
          "Every command takes either form, local or a URL.\n\ncommands:\n";
    for (const Command &c : COMMANDS) {
        os << "  " << c.name;
        for (size_t k = strlen(c.name); k < 12; k++) os << ' ';
        os << c.summary << "\n";
    }
#ifndef HAL3_CONVERT
    os << "  (convert is not available: this hal was built without HDF5)\n";
#endif
    os << "\nhal <command> --help describes a command.\n";
}
}

int main(int argc, char **argv) {
    if (argc < 2 || !strcmp(argv[1], "--help") || !strcmp(argv[1], "-h") || !strcmp(argv[1], "help")) {
        usage(argc < 2 ? cerr : cout);
        return argc < 2 ? 1 : 0;
    }
    for (const Command &c : COMMANDS) {
        if (strcmp(argv[1], c.name)) continue;
        /* getopt reports errors under argv[0]: make that "hal <command>" */
        string prog = string("hal ") + c.name;
        argv[1] = &prog[0];
        return c.main(argc - 1, argv + 1);
    }
    if (!strcmp(argv[1], "convert"))
        cerr << "hal: convert is not available: this hal was built without HDF5" << endl;
    else
        cerr << "hal: unknown command '" << argv[1] << "'" << endl;
    usage(cerr);
    return 1;
}
