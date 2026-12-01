/*
 * HAL format 3 behind blockViz's C interface (halBlockViz.h), for the UCSC Genome Browser.
 *
 * halBlockViz.cpp hands a call here when its path is a format 3 alignment or its handle
 * one of these, so the browser links the same symbols for both formats.  The structs
 * returned are halBlockViz.h's, allocated with malloc, and freed by its halFree*
 * functions.
 *
 * Threads: every function may be called from several threads at once (hgTracks loads
 * tracks on parallel threads).  The handle table has its own lock, never held during
 * I/O; an alignment is shared by its callers, and each call reads through its own
 * cursors and DNA handles.
 *
 * Errors: no exception leaves these functions.  The message goes to *errStr (malloc'd)
 * or, when errStr is NULL, to stderr, and the call returns its failure value (NULL or
 * -1), where blockViz on HDF5 throws.
 *
 * Blocks are HAL's (BlockMapper and blockViz's snake filter, chainReferenceParalogies,
 * and target dupes, processTargetDupes), on liftover pieces instead of HAL segments: the
 * same aligned bases, in fewer, longer blocks.  Not yet: map-back adjacencies
 * (mapBackAdjacencies is accepted and adds nothing), halGetMaf, zoom levels.
 */
#ifndef _HAL3BLOCKVIZ_H
#define _HAL3BLOCKVIZ_H

#include "halBlockViz.h"

#ifdef __cplusplus
extern "C" {
#endif

/* set in every format 3 handle, so both kinds live in one process */
#define HAL3BV_HANDLE_BIT (1 << 30)

/* Is path a format 3 alignment: a pack, a directory holding a manifest, or a manifest;
 * local or a URL?  Reads a few bytes; 0 on any failure. */
int hal3bv_is_format3(const char *path);

/* A handle for path, the same one again for the same path; -1 on failure */
int hal3bv_open(const char *path, char **errStr);
int hal3bv_close(int handle, char **errStr);
/* nothing is held per genome: checks the genome exists */
int hal3bv_close_genome(int handle, const char *genomeName, char **errStr);

struct hal_species_t *hal3bv_get_species(int handle, char **errStr);
struct hal_species_t *hal3bv_get_coalescence_limits(int handle, const char *qSpecies, const char *tSpecies,
                                                    char **errStr);
struct hal_chromosome_t *hal3bv_get_chroms(int handle, const char *speciesName, char **errStr);
char *hal3bv_get_dna(int handle, const char *speciesName, const char *chromName, hal_int_t start, hal_int_t end,
                     char **errStr);
hal_int_t hal3bv_get_max_lod_query_length(int handle, char **errStr);
struct hal_metadata_t *hal3bv_get_genome_metadata(int handle, const char *genomeName, char **errStr);

struct hal_block_results_t *hal3bv_get_blocks(int handle, const char *qSpecies, const char *tSpecies, const char *tChrom,
                                              hal_int_t tStart, hal_int_t tEnd, hal_int_t tReversed,
                                              hal_seqmode_type_t seqMode, hal_dup_type_t dupMode, int mapBackAdjacencies,
                                              const char *coalescenceLimitName, char **errStr);

#ifdef __cplusplus
}
#endif

#endif
