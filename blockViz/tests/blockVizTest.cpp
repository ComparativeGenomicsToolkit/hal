/*
 * This is done mostly using C style since testing C interface, done in C++ to
 * use option parser.
 */
#include "halBlockViz.h"
#include "hal3BlockViz.h"
#include "halCLParser.h"
#include <pthread.h>
#include <stdexcept>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <string>

// for debugging
#define UDC_DEBUG_VERBOSE

#ifdef ENABLE_UDC
#ifdef __cplusplus
extern "C" {
#endif
#include "common.h"
#include "udc2.h"
#include "verbose.h"
#ifdef __cplusplus
}
#endif
#endif

struct bv_args_t {
    char *path;
    char *qSpecies;
    char *tSpecies;
    char *tChrom;
    int tStart;
    int tEnd;
    int doSeq;
    int doDupes;
    int numThreads;
    char *coalescenceLimit;
    int verbose;
    int udcVerbose;
    hal_dup_type_t dupMode;
    int mapBack;
    int tReversed;
    int dump;
    int info;
};

static void initParser(hal::CLParser &optionsParser) {
    optionsParser.setDescription("Test blockViz code from command line");
    optionsParser.addOptionFlag("verbose", "verbose tracing", false);
    optionsParser.addOptionFlag("doSeq", "get seqeuence", false);
    optionsParser.addOptionFlag("doDupes", "get duplicate regions", false);
    optionsParser.addOption("numThreads", "number of threads for thread tests", 10);
    optionsParser.addOption("coalescenceLimit", "coalescence limit specices, default is none", "");
    optionsParser.addOption("dupMode", "none, query or target (query and target dupes)", "target");
    optionsParser.addOptionFlag("noMapBack", "do not map back adjacencies", false);
    optionsParser.addOptionFlag("tReversed", "the target range reversed", false);
    optionsParser.addOptionFlag("dump", "print every block and target dupe list in full, tab-separated", false);
    optionsParser.addOptionFlag("info",
                                "print the species, tSpecies' chromosomes and metadata, the coalescence limits, the "
                                "maximum LOD query length and the DNA of the target range, then stop",
                                false);
    optionsParser.addArgument("halLodPath", "path to HAL or LOD file");
    optionsParser.addArgument("qSpecies", "query species name");
    optionsParser.addArgument("tSpecies", "target species name");
    optionsParser.addArgument("tChrom", "target chromosome");
    optionsParser.addArgument("tStart", "zero based start in target");
    optionsParser.addArgument("tEnd", "half-open end in target");
}

static char *argStr(hal::CLParser &optionsParser, const std::string &name) {
    // need to leak memory, as string is transient
    std::string *val = new std::string(optionsParser.getArgument<std::string>(name));
    return const_cast<char *>(val->c_str());
}

static char *optionStrOrNull(hal::CLParser &optionsParser, const std::string &name) {
    // need to leak memory, as string is transient
    std::string *val = new std::string(optionsParser.getOption<std::string>(name));
    if (val->empty()) {
        return NULL;
    } else {
        return const_cast<char *>(val->c_str());
    }
}

static bool parseArgs(int argc, char **argv, bv_args_t *args) {
    hal::CLParser optionsParser(hal::READ_ACCESS);
    initParser(optionsParser);
    try {
        optionsParser.parseOptions(argc, argv);
    } catch (hal_exception &e) {
        std::cerr << e.what() << std::endl;
        optionsParser.printUsage(std::cerr);
        return false;
    }
    args->path = argStr(optionsParser, "halLodPath");
    args->qSpecies = argStr(optionsParser, "qSpecies");
    args->tSpecies = argStr(optionsParser, "tSpecies");
    args->tChrom = argStr(optionsParser, "tChrom");
    args->tStart = optionsParser.get<int>("tStart");
    args->tEnd = optionsParser.get<int>("tEnd");
    args->doSeq = optionsParser.get<bool>("doSeq");
    args->doDupes = optionsParser.get<bool>("doDupes");
    args->numThreads = optionsParser.get<int>("numThreads");
    args->coalescenceLimit = optionStrOrNull(optionsParser, "coalescenceLimit");
    args->verbose = optionsParser.get<bool>("verbose");
    std::string dupMode = optionsParser.getOption<std::string>("dupMode");
    if (dupMode == "none") {
        args->dupMode = HAL_NO_DUPS;
    } else if (dupMode == "query") {
        args->dupMode = HAL_QUERY_DUPS;
    } else if (dupMode == "target") {
        args->dupMode = HAL_QUERY_AND_TARGET_DUPS;
    } else {
        std::cerr << "--dupMode must be none, query or target" << std::endl;
        return false;
    }
    args->mapBack = !optionsParser.get<bool>("noMapBack");
    args->tReversed = optionsParser.get<bool>("tReversed");
    args->dump = optionsParser.get<bool>("dump");
    args->info = optionsParser.get<bool>("info");
    return true;
}

static void printBlock(FILE *file, struct hal_block_t *b) {
    fprintf(file, "chr:%s, tSt:%ld, qSt:%ld, size:%ld, strand:%c: tgt : %.10s query: %.10s\n", b->qChrom, b->tStart, b->qStart,
            b->size, b->strand, b->tSequence, b->qSequence);
}

static void printDupeList(FILE *file, struct hal_target_dupe_list_t *d) {
    fprintf(file, "tDupe id:%ld qCrhom:%s\n", d->id, d->qChrom);
    for (hal_target_range_t *tr = d->tRange; tr; tr = tr->next) {
        fprintf(file, " tSt:%ld size:%ld\n", tr->tStart, tr->size);
    }
}

/* every block and target dupe list in full: --dump's output, and what the thread test compares */
static std::string dumpResults(const struct hal_block_results_t *results) {
    std::string out;
    char buf[256];
    for (const hal_block_t *b = results->mappedBlocks; b; b = b->next) {
        snprintf(buf, sizeof buf, "\t%ld\t%ld\t%ld\t%c\t", b->tStart, b->qStart, b->size, b->strand);
        out += std::string("block\t") + b->qChrom + buf + (b->tSequence ? b->tSequence : "") + "\t" +
               (b->qSequence ? b->qSequence : "") + "\n";
    }
    for (const hal_target_dupe_list_t *d = results->targetDupeBlocks; d; d = d->next) {
        for (const hal_target_range_t *r = d->tRange; r; r = r->next) {
            snprintf(buf, sizeof buf, "dupe\t%ld\t%s\t%ld\t%ld\n", d->id, d->qChrom, r->tStart, r->size);
            out += buf;
        }
    }
    return out;
}

static struct hal_block_results_t *getBlocks(bv_args_t *args, int handle) {
    hal_seqmode_type_t sm = HAL_NO_SEQUENCE;
    if (args->doSeq != 0) {
        sm = HAL_LOD0_SEQUENCE;
    }
    return halGetBlocksInTargetRange(handle, args->qSpecies, args->tSpecies, args->tChrom, args->tStart, args->tEnd,
                                     args->tReversed, sm, args->dupMode, args->mapBack, args->coalescenceLimit, NULL);
}

/* Verify that the coalescence limit is possible. */
static bool checkCoalescenceLimit(int handle, struct bv_args_t *args) {
    hal_species_t *coalescenceLimits = halGetPossibleCoalescenceLimits(handle, args->qSpecies, args->tSpecies, NULL);
    hal_species_t *curSpecies = coalescenceLimits;
    bool found = false;
    while ((curSpecies != NULL) && !found) {
        if (strcmp(curSpecies->name, args->coalescenceLimit) == 0) {
            found = true;
        } else {
            curSpecies = curSpecies->next;
        }
    }
    halFreeSpeciesList(coalescenceLimits);
    if (!found) {
        fprintf(stderr, "Coalescence limit %s is not in the set of valid "
                        "coalescence limits for this mapping\n",
                args->coalescenceLimit);
    }
    return found;
}

/* the thread test: threads open the same path (so share its handle) and get the same blocks,
 * which must equal the serial result.  HDF5 reads are serialized only under ENABLE_UDC, so
 * HDF5 runs it only there; a format 3 handle runs it in any build. */
static bool someThreadsFailed = false;
static std::string serialResult;

static void getBlocksTest(struct bv_args_t *args) {
    int handle = halOpenHalOrLod(args->path, NULL);
    if (handle < 0) {
        someThreadsFailed = true;
    } else {
        hal_block_results_t *results = getBlocks(args, handle);
        if (results == NULL || dumpResults(results) != serialResult) {
            someThreadsFailed = true;
        }
        halFreeBlockResults(results);
    }
}

static void *getBlocksWrapper(void *voidArgs) {
    struct bv_args_t *args = static_cast<struct bv_args_t *>(voidArgs);
    try {
        getBlocksTest(args);
    } catch (std::runtime_error &ex) {
        std::cerr << "[" << pthread_self() << "] "
                  << "getBlocksTest runtime_error: " << ex.what() << std::endl;
        someThreadsFailed = true;
    } catch (...) {
        std::cerr << "[" << pthread_self() << "] "
                  << "getBlocksTest other exception: " << std::endl;
        someThreadsFailed = true;
    }
    pthread_exit(NULL);
    return NULL;
}

static bool runThreadTest(bv_args_t *args) {
    pthread_t threads[args->numThreads];
    fprintf(stderr, "\nTesting %d threads\n", args->numThreads);
    for (size_t t = 0; t < args->numThreads; ++t) {
        pthread_create(&threads[t], NULL, getBlocksWrapper, args);
    }
    // wait for completion
    for (size_t t = 0; t < args->numThreads; ++t) {
        pthread_join(threads[t], NULL);
    }
    if (someThreadsFailed) {
        fprintf(stderr, "a thread failed, or its blocks differed from the serial run's\n");
        return false;
    }
    return true;
}

static bool runSingleTest(bv_args_t *args, int handle) {
    struct hal_block_results_t *results = getBlocks(args, handle);
    if (results == NULL) {
        fprintf(stderr, "halGetBlocksInTargetRange returned NULL\n");
        return false;
    }
    serialResult = dumpResults(results);
    if (args->dump) {
        fputs(serialResult.c_str(), stdout);
    }
    hal_int_t blockCnt = 0;
    hal_int_t baseCnt = 0;
    struct hal_block_t *cur = results->mappedBlocks;
    while (cur != NULL) {
        blockCnt++;
        baseCnt += cur->size;
        if (args->verbose) {
            printBlock(stdout, cur);
        }
        cur = cur->next;
    }
    struct hal_target_dupe_list_t *dupeList = results->targetDupeBlocks;
    while (dupeList != NULL) {
        if (args->verbose) {
            printDupeList(stdout, dupeList);
        }
        dupeList = dupeList->next;
    }
    halFreeBlockResults(results);
    std::cerr << "blockCnt: " << blockCnt << std::endl;
    std::cerr << "baseCnt: " << baseCnt << std::endl;
    return true;
}

/* --info: everything but blocks, through the C interface */
static bool printInfo(bv_args_t *args, int handle) {
    hal_species_t *species = halGetSpecies(handle, NULL);
    for (hal_species_t *s = species; s; s = s->next) {
        printf("species\t%s\t%ld\t%ld\t%s\t%g\n", s->name, s->length, s->numChroms, s->parentName ? s->parentName : "",
               s->parentBranchLength);
    }
    halFreeSpeciesList(species);
    hal_chromosome_t *chroms = halGetChroms(handle, args->tSpecies, NULL);
    for (hal_chromosome_t *c = chroms; c; c = c->next) {
        printf("chrom\t%s\t%ld\n", c->name, c->length);
    }
    halFreeChromList(chroms);
    hal_species_t *limits = halGetPossibleCoalescenceLimits(handle, args->qSpecies, args->tSpecies, NULL);
    for (hal_species_t *s = limits; s; s = s->next) {
        printf("limit\t%s\n", s->name);
    }
    halFreeSpeciesList(limits);
    hal_metadata_t *meta = halGetGenomeMetadata(handle, args->tSpecies, NULL);
    for (hal_metadata_t *m = meta; m; m = m->next) {
        printf("meta\t%s\t%s\n", m->key, m->value);
    }
    halFreeMetadataList(meta);
    printf("maxLodQueryLength\t%ld\n", halGetMaxLODQueryLength(handle, NULL));
    char *errStr = NULL;
    char *dna = halGetDna(handle, args->tSpecies, args->tChrom, args->tStart, args->tEnd, &errStr);
    if (dna == NULL) {
        fprintf(stderr, "halGetDna: %s\n", errStr ? errStr : "failed");
        free(errStr);
        return false;
    }
    printf("dna\t%s\n", dna);
    free(dna);
    return true;
}

static bool runTest(bv_args_t *args, int handle) {
    if (args->info) {
        return printInfo(args, handle);
    }
    if (args->coalescenceLimit != NULL) {
        if (!checkCoalescenceLimit(handle, args)) {
            return false;
        }
    }
    if (!runSingleTest(args, handle)) {
        return false;
    }
#ifdef ENABLE_UDC
    bool threadSafe = true;
#else
    bool threadSafe = (handle & HAL3BV_HANDLE_BIT) != 0;
#endif
    if (args->numThreads > 0 && threadSafe) {
        if (!runThreadTest(args)) {
            return false;
        }
    }
    return true;
}

int main(int argc, char **argv) {
    bv_args_t args;
    if (!parseArgs(argc, argv, &args)) {
        return 1;
    }

    int handle = halOpenHalOrLod(args.path, NULL);
    if (handle < 0) {
        std::cerr << "ERROR: open failed: " << args.path << std::endl;
        return 1;
    }
    if (!runTest(&args, handle)) {
        std::cerr << "ERROR: test failed" << std::endl;
        return 1;
    }
    std::cerr << "Tests successful!" << std::endl;
    return 0;
}
