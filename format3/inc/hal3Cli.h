/*
 * HAL format 3: the `hal` command line.
 *
 * One binary, `hal <command> [options] <args>`, as vg and samtools.  Each command is a
 * function main_<name>(argc, argv) with argv[0] its name, parsing its options with
 * getopt_long; positional arguments keep the order of the HAL tool each replaces.
 */
#ifndef _HAL3CLI_H
#define _HAL3CLI_H

#include <cstdint>
#include <functional>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

namespace hal3 {

class Alignment;
class Genome;

/* A command-line mistake: reported with a pointer to --help, exit status 1. */
struct CliError : public std::runtime_error {
    explicit CliError(const std::string &what) : std::runtime_error(what) {}
};

/* Whole numbers and decimals from option values; CliError names the option. */
int64_t parseInt(const char *option, const char *value);
double parseDouble(const char *option, const char *value);

/* Run a command: exceptions become "hal <command>: message" on stderr and status 1. */
int runCommand(const char *command, const std::function<int()> &body);

/* hal coverage's counts, which hal stats --coverage and --allCoverage share: for each
 * genome of rows, h[k] = the reference bases it covers at least k+1 times.  A reference
 * base is covered by the bases of a genome that liftover to it gives -- paralogs
 * included, through the common ancestor, as halCoverage -- or with columns by those in
 * the base's whole column (hal maf's), as halStats --coverage; the reference covers
 * each of its bases once itself, and again for each other copy.  Exact over every base
 * of the reference (or of refSequence), or numSamples positions drawn as halCoverage
 * draws them.  The same for any number of threads.  Throws std::runtime_error. */
struct CoverageOptions {
    bool columns = false;
    int64_t numSamples = 0, seed = 0, threads = 1, chunk = 2000000;
    std::string refSequence;    /* "" for every sequence */
    bool bySequence = false;    /* also the counts of each sequence */
};
typedef std::vector<uint64_t> CoverageHist;
struct CoverageCounts {
    std::map<const Genome *, CoverageHist> whole;
    std::map<uint32_t, std::map<const Genome *, CoverageHist>> bySequence;
    std::vector<uint32_t> sequences;   /* the reference's, counted */
};
CoverageCounts countCoverage(const Alignment &alignment, const Genome *ref, const std::vector<const Genome *> &rows,
                             const CoverageOptions &opts);

/* The commands. */
/* hal liftover --wig (cmd_wig.cpp): a wig on src lifted to each target, each target base
 * the maximum of the scores mapped to it.  Several targets: outPath is a directory. */
struct WigLiftoverOptions {
    bool dupes = true;
    const Genome *coalescenceLimit = nullptr;
    int decimals = -1;          /* below 0: %g */
    bool bgzip = false, ucsc = false;
    int64_t threads = 1;
};
void liftoverWig(const Alignment &alignment, const Genome *src, const std::string &wigPath, const std::vector<const Genome *> &targets,
                 const std::string &outPath, const WigLiftoverOptions &opts);

int main_convert(int argc, char **argv);
int main_validate(int argc, char **argv);
int main_liftover(int argc, char **argv);
int main_paf(int argc, char **argv);
int main_maf(int argc, char **argv);
int main_fasta(int argc, char **argv);
int main_stats(int argc, char **argv);
int main_coverage(int argc, char **argv);
int main_depth(int argc, char **argv);
int main_mutations(int argc, char **argv);
int main_pack(int argc, char **argv);
int main_unpack(int argc, char **argv);
int main_ls(int argc, char **argv);
int main_update(int argc, char **argv);
int main_merge(int argc, char **argv);
int main_import(int argc, char **argv);
int main_likelihoods(int argc, char **argv);
int main_posteriors(int argc, char **argv);
int main_wig(int argc, char **argv);
int main_columns(int argc, char **argv);
int main_4d(int argc, char **argv);
}

#endif
