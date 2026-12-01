/*
 * HAL format 3 behind blockViz's C interface.  See hal3BlockViz.h.
 *
 * The blocks follow blockViz on HAL -- blockViz/impl/halBlockViz.cpp (readBlocks,
 * readBlock, chainReferenceParalogies, processTargetDupes) and BlockMapper -- on the
 * mapped segments of hal3Liftover.h, so that the snakes show the same aligned bases.
 * Where it differs in form, the comments say which HAL code it stands for.
 */
#include "hal3BlockViz.h"
#include "hal3Alignment.h"
#include "hal3Liftover.h"
#include "hal3Manifest.h"
#include "hal3Store.h"

#include <sys/stat.h>

#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <deque>
#include <limits>
#include <map>
#include <memory>
#include <mutex>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

using namespace std;
using namespace hal3;

namespace {

/* ---------------------------------------------------------------- handles */

struct Handle {
    string path;
    shared_ptr<const Alignment> aln;
};

mutex handlesLock;                   /* guards handles and format3Paths; held for no I/O */
map<int, Handle> handles;
map<string, bool> format3Paths;      /* hal3bv_is_format3's answers, so a reopen costs no reads */

shared_ptr<const Alignment> alignmentOf(int handle) {
    lock_guard<mutex> guard(handlesLock);
    auto it = handles.find(handle);
    if (it == handles.end()) throw runtime_error("handle " + to_string(handle) + " not found");
    return it->second.aln;
}

/* blockViz's handleError, but with no exception when errStr is NULL */
void report(const string &msg, char **errStr) {
    if (errStr) {
        *errStr = strdup(msg.c_str());
    } else {
        fprintf(stderr, "%s\n", msg.c_str());
    }
}

char *copyString(const string &s) {
    char *c = strdup(s.c_str());
    if (!c) throw bad_alloc();
    return c;
}

template <typename T> T *allocZeroed() {
    T *p = (T *)calloc(1, sizeof(T));
    if (!p) throw bad_alloc();
    return p;
}

const Genome *needGenome(const Alignment &aln, const string &name, int handle, const string &role) {
    const Genome *g = aln.genome(name);
    if (!g) throw runtime_error(role + " " + name + " not found in alignment with handle " + to_string(handle));
    return g;
}

hal_species_t *speciesOf(const Alignment &aln, const Genome *g) {
    const GenomeEntry *e = aln.manifest().find(g->name());
    hal_species_t *s = allocZeroed<hal_species_t>();
    s->name = copyString(g->name());
    s->length = e ? (hal_int_t)e->length : 0;
    s->numChroms = e ? (hal_int_t)e->numSequences : 0;   /* from the manifest: no genome file opened */
    if (g->parent()) {
        s->parentName = copyString(g->parent()->name());
        s->parentBranchLength = e && e->branchLength >= 0 ? e->branchLength : 0;
    }
    return s;
}

/* bytes at the start of a URL, or false */
bool urlHead(const string &url, string &head) {
    lmap_io *io = lmap_io_open_url(url.c_str());
    if (!io) return false;
    int64_t n = min<int64_t>(lmap_io_size(io), 32);
    head.assign((size_t)max<int64_t>(n, 0), '\0');
    bool ok = n > 0 && lmap_pread(io, &head[0], 0, n) == 0;
    lmap_io_close(io);
    return ok;
}

/* bytes at the start of a local file, or false */
bool fileHead(const string &path, string &head) {
    FILE *f = fopen(path.c_str(), "rb");
    if (!f) return false;
    char buf[32];
    size_t n = fread(buf, 1, sizeof buf, f);
    fclose(f);
    head.assign(buf, n);
    return true;
}

/* the lists' own free functions are blockViz's (halBlockViz.cpp); these, for failures
 * part way, keep libHal3 from depending on libHalBlockViz */
void freeSpecies(hal_species_t *s) {
    while (s) {
        hal_species_t *next = s->next;
        free(s->name);
        free(s->parentName);
        free(s);
        s = next;
    }
}

void freeChroms(hal_chromosome_t *c) {
    while (c) {
        hal_chromosome_t *next = c->next;
        free(c->name);
        free(c);
        c = next;
    }
}

void freeMetadata(hal_metadata_t *m) {
    while (m) {
        hal_metadata_t *next = m->next;
        free(m->key);
        free(m->value);
        free(m);
        m = next;
    }
}

bool isPackHead(const string &head) { return head.size() >= 8 && memcmp(head.data(), PACK_MAGIC, 8) == 0; }

bool detectFormat3(const string &path) {
    string head;
    if (path.find("://") != string::npos) {
        if (urlHead(path, head) && (isPackHead(head) || Manifest::isManifest(head))) return true;
        string dir = path;
        while (dir.size() > 1 && dir.back() == '/') dir.pop_back();
        return urlHead(dir + "/" + MANIFEST_NAME, head) && Manifest::isManifest(head);
    }
    struct stat st;
    if (stat(path.c_str(), &st) != 0) return false;
    if (S_ISDIR(st.st_mode)) return fileHead(path + "/" + MANIFEST_NAME, head) && Manifest::isManifest(head);
    return fileHead(path, head) && (isPackHead(head) || Manifest::isManifest(head));
}

/* ---------------------------------------------------------------- blocks */

/* blockViz's chainReferenceParalogies, on segs in MappedSegmentSet order: of each class of
 * segments with the same query interval (several reference copies of one query
 * interval), keep the copy that best extends an open chain (or else the leftmost on the
 * query), and drop the chains under minChainPct of all chained bases.  paraSet: every
 * segment of a class of more than one (outParalogies), dropped or not, in order;
 * paralogous: for each segment kept, whether it is in paraSet. */
void chainReferenceParalogies(vector<MappedSeg> &segs, vector<bool> &paralogous, vector<MappedSeg> &paraSet,
                              double minChainPct = 0.025) {
    vector<vector<size_t>> chains;
    vector<int64_t> chainSizes;
    deque<int64_t> chainStack;   /* indexes in chains of the open chains */
    vector<bool> drop(segs.size(), false), para(segs.size(), false);

    for (size_t i = 0; i < segs.size();) {
        /* the equivalence class of identical query (MappedSegment target) intervals */
        size_t j = i + 1;
        int64_t copies = 1;
        while (j < segs.size() && (segs[j].tStart() == segs[i].tStart() || segs[j].tEnd() == segs[i].tStart())) {
            ++j;
            ++copies;
        }

        /* greedily choose a chain to add this to */
        int64_t bestScore = -(int64_t)numeric_limits<int32_t>::max();
        int64_t bestStackIdx = -1;
        size_t best = segs.size(), leftmost = segs.size();
        int64_t leftSrcPos = numeric_limits<int64_t>::max();
        for (size_t k = i; k < j; ++k) {
            for (int64_t csi = (int64_t)chainStack.size() - 1; csi >= 0; --csi) {
                const MappedSeg &chainBack = segs[chains[chainStack[csi]].back()];
                int64_t srcDelta = segs[k].sStart() - chainBack.sEnd();
                if (segs[k].tRev) srcDelta = -srcDelta;
                int64_t tgtDelta = segs[k].tStart() - chainBack.tEnd();
                if (srcDelta >= 0 && tgtDelta >= 0) {
                    int64_t score = chainSizes[chainStack[csi]] * 2 - tgtDelta - srcDelta;
                    if (score > bestScore) {
                        bestStackIdx = csi;
                        bestScore = score;
                        best = k;
                    }
                }
            }
            /* with no chain, the leftmost on the query */
            int64_t mpos = min(segs[k].tStart(), segs[k].tEnd());
            if (mpos < leftSrcPos) {
                leftSrcPos = mpos;
                leftmost = k;
            }
        }

        if (bestStackIdx < 0) {
            best = leftmost;
            chains.push_back({best});
            chainSizes.push_back(segs[best].length());
            chainStack.push_back((int64_t)chains.size() - 1);
        } else {
            chains[chainStack[bestStackIdx]].push_back(best);
            chainSizes[chainStack[bestStackIdx]] += segs[best].length();
            /* close the chains opened after it */
            while ((int64_t)chainStack.size() - 1 > bestStackIdx) chainStack.pop_back();
        }

        if (copies > 1) {
            for (size_t k = i; k < j; ++k) {
                para[k] = true;
                paraSet.push_back(segs[k]);
                if (k != best) drop[k] = true;
            }
        }
        i = j;
    }

    /* drop the small chains */
    int64_t total = 0;
    for (int64_t s : chainSizes) total += s;
    for (size_t c = 0; c < chains.size(); ++c)
        if ((double)chainSizes[c] / (double)total < minChainPct)
            for (size_t k : chains[c]) drop[k] = true;

    size_t n = 0;
    paralogous.clear();
    for (size_t k = 0; k < segs.size(); ++k) {
        if (drop[k]) continue;
        segs[n++] = segs[k];
        paralogous.push_back(para[k]);
    }
    segs.resize(n);
}

/* blockViz's processTargetDupes: the reference copies of each class of paraSet as one
 * dupe list (merged with the lists that extend it), ids shared by lists that overlap on
 * the reference */
hal_target_dupe_list_t *processTargetDupes(const vector<MappedSeg> &paraSet, const Genome *t, uint32_t tSeq) {
    /* a dupe list: the reference starts of homologous intervals, and their length */
    vector<pair<set<int64_t>, int64_t>> dupeLists;
    for (size_t i = 0; i < paraSet.size();) {
        size_t j = i + 1;
        while (j < paraSet.size() &&
               (paraSet[j].tStart() == paraSet[i].tStart() || paraSet[j].tEnd() == paraSet[i].tStart()))
            ++j;
        set<int64_t> starts;
        for (size_t k = i; k < j; ++k) starts.insert(paraSet[k].sStart());
        dupeLists.push_back(make_pair(starts, paraSet[i].length()));
        i = j;
    }

    sort(dupeLists.begin(), dupeLists.end(),
         [](const pair<set<int64_t>, int64_t> &a, const pair<set<int64_t>, int64_t> &b) {
             return *a.first.begin() < *b.first.begin();
         });

    /* merge the dupe lists */
    for (int64_t i = 0; i < (int64_t)dupeLists.size(); ++i) {
        if (dupeLists[i].second <= 0) continue;
        for (int64_t j = i + 1; j < (int64_t)dupeLists.size(); ++j) {
            bool merged = false;
            if (dupeLists[j].first.size() == dupeLists[i].first.size()) {
                auto k1 = dupeLists[i].first.begin();
                auto k2 = dupeLists[j].first.begin();
                int64_t minExtension = numeric_limits<int64_t>::max();
                for (; k1 != dupeLists[i].first.end(); ++k1, ++k2) {
                    /* how much the left side of k2 overlaps k1: 0 adjacent, >0 overlap,
                     * <0 disjoint */
                    int64_t leftOverlap = -1;
                    if (*k2 >= *k1) {
                        leftOverlap = (*k1 + dupeLists[i].second) - *k2;
                        if (leftOverlap > 0) leftOverlap = min(leftOverlap, dupeLists[j].second);
                    }
                    /* anything remaining after the overlap can be an extension */
                    int64_t rightExtension = leftOverlap < 0 ? -1 : leftOverlap - dupeLists[j].second;
                    minExtension = min(minExtension, rightExtension);
                }
                if (minExtension == 0) {
                    dupeLists[j].second = 0;   /* j contained in i */
                } else if (minExtension > 0) {
                    dupeLists[i].second += minExtension;
                    dupeLists[j].second -= minExtension;
                }
                merged = minExtension >= 0;
            }
            if (!merged) break;
        }
    }

    /* the C structs */
    hal_target_dupe_list_t *head = nullptr, *tail = nullptr;
    int64_t curId = 0;
    const string chromName = t->sequenceName(tSeq);
    const int64_t chromOffset = t->sequenceStart(tSeq);
    int64_t prev = -1;
    for (int64_t i = 0; i < (int64_t)dupeLists.size(); ++i) {
        if (dupeLists[i].second == 0) continue;   /* merged */
        hal_target_dupe_list_t *dupe = allocZeroed<hal_target_dupe_list_t>();
        if (prev >= 0) {
            /* id smoothing: overlapping adjacent sets share an id */
            int64_t prevEnd = *dupeLists[prev].first.begin() + dupeLists[prev].second;
            if (*dupeLists[i].first.begin() > prevEnd) ++curId;
        }
        dupe->id = curId;
        dupe->qChrom = copyString(chromName);
        hal_target_range_t *rangeTail = nullptr;
        for (int64_t start : dupeLists[i].first) {
            hal_target_range_t *range = allocZeroed<hal_target_range_t>();
            range->tStart = start - chromOffset;
            range->size = dupeLists[i].second;
            if (!rangeTail) {
                dupe->tRange = range;
            } else {
                rangeTail->next = range;
            }
            rangeTail = range;
        }
        if (!head) {
            head = dupe;
        } else {
            tail->next = dupe;
        }
        tail = dupe;
        prev = i;
    }
    return head;
}

/* blockViz's readBlock: the block of fragments of segs (reference = the source) */
void readBlock(hal_block_t *cur, const vector<MappedSeg> &segs, const vector<size_t> &fragments, const Genome *t,
               uint32_t tSeq, const Genome *q, DnaReader *dna) {
    const MappedSeg &first = segs[fragments.front()], &last = segs[fragments.back()];
    const uint32_t qSeq = first.tSeq;

    /* the query sequence's name without its "genome." prefix */
    string qName = q->sequenceName(qSeq);
    size_t prefix = qName.find(q->name() + '.') != 0 ? 0 : q->name().size() + 1;
    cur->qChrom = copyString(qName.substr(prefix));

    int64_t sLo = min(first.sLo, last.sLo), sHi = max(first.sHi, last.sHi);
    cur->tStart = sLo - t->sequenceStart(tSeq);
    cur->qStart = min(first.tLo, last.tLo) - q->sequenceStart(qSeq);
    cur->size = sHi - sLo + 1;
    cur->strand = first.tRev ? '-' : '+';
    if (dna) {
        string qDna, tDna;
        dna->fetch(q, qSeq, cur->qStart, cur->qStart + cur->size, qDna);
        dna->fetch(t, tSeq, cur->tStart, cur->tStart + cur->size, tDna);
        if (cur->strand == '-') reverseComplement(qDna);
        cur->qSequence = copyString(qDna);
        cur->tSequence = copyString(tDna);
    }
}

void freeResults(hal_block_results_t *results) {
    if (!results) return;
    for (hal_block_t *b = results->mappedBlocks; b;) {
        hal_block_t *next = b->next;
        free(b->qSequence);
        free(b->tSequence);
        free(b->qChrom);
        free(b);
        b = next;
    }
    for (hal_target_dupe_list_t *d = results->targetDupeBlocks; d;) {
        hal_target_dupe_list_t *next = d->next;
        for (hal_target_range_t *r = d->tRange; r;) {
            hal_target_range_t *rn = r->next;
            free(r);
            r = rn;
        }
        free(d->qChrom);
        free(d);
        d = next;
    }
    free(results);
}

/* blockViz's readBlocks: [absStart, absEnd] (inclusive, genome coordinates) of sequence
 * tSeq of t, mapped to q */
hal_block_results_t *readBlocks(const Alignment &aln, const Genome *t, uint32_t tSeq, int64_t absStart, int64_t absEnd,
                                bool tReversed, const Genome *q, bool getDna, bool dupes, bool targetDupes,
                                const Genome *coalescenceLimit) {
    CursorCache cursors;
    const int64_t tOff = t->sequenceStart(tSeq);
    /* BlockMapper's mapping: a reversed target maps as a BED line on '-' does */
    vector<MappedSeg> segs = mappedSegments(t, tSeq, absStart - tOff, absEnd + 1 - tOff, q, dupes,
                                            dupes ? coalescenceLimit : nullptr, cursors, tReversed);
    vector<bool> paralogous(segs.size(), false);
    vector<MappedSeg> paraSet;
    if (dupes && q != t) chainReferenceParalogies(segs, paralogous, paraSet);
    const set<int64_t> targetCuts{absStart, absEnd};   /* BlockMapper's absRefFirst, absRefLast */

    unique_ptr<DnaReader> dna(getDna ? new DnaReader(aln) : nullptr);
    hal_block_results_t *results = allocZeroed<hal_block_results_t>();
    try {
        hal_block_t *prev = nullptr;
        extractBlocks(
            segs,
            [&](const vector<size_t> &fragments) {
                hal_block_t *cur = allocZeroed<hal_block_t>();
                if (!prev) {
                    results->mappedBlocks = cur;
                } else {
                    prev->next = cur;
                }
                prev = cur;
                readBlock(cur, segs, fragments, t, tSeq, q, dna.get());
            },
            &paralogous, &targetCuts);
        if (targetDupes && !paraSet.empty()) results->targetDupeBlocks = processTargetDupes(paraSet, t, tSeq);
    } catch (...) {
        freeResults(results);
        throw;
    }
    return results;
}
}

/* ---------------------------------------------------------------- the C interface */

extern "C" int hal3bv_is_format3(const char *path) {
    if (!path) return 0;
    try {
        {
            lock_guard<mutex> guard(handlesLock);
            auto it = format3Paths.find(path);
            if (it != format3Paths.end()) return it->second;
        }
        bool yes = detectFormat3(path);
        lock_guard<mutex> guard(handlesLock);
        format3Paths[path] = yes;
        return yes;
    } catch (...) {
        return 0;
    }
}

extern "C" int hal3bv_open(const char *path, char **errStr) {
    try {
        {
            lock_guard<mutex> guard(handlesLock);
            for (const auto &h : handles)
                if (h.second.path == path) return h.first;
        }
        shared_ptr<const Alignment> aln = make_shared<const Alignment>(string(path));   /* reads outside the lock */
        lock_guard<mutex> guard(handlesLock);
        for (const auto &h : handles)
            if (h.second.path == path) return h.first;   /* another thread opened it meanwhile */
        int handle = handles.empty() ? HAL3BV_HANDLE_BIT : handles.rbegin()->first + 1;
        handles[handle] = Handle{path, aln};
        return handle;
    } catch (exception &e) {
        report("openLodOrHal error: " + string(path) + ": " + e.what(), errStr);
    } catch (...) {
        report("openLodOrHal error: " + string(path) + ": unknown exception", errStr);
    }
    return -1;
}

extern "C" int hal3bv_close(int handle, char **errStr) {
    shared_ptr<const Alignment> closing;   /* released after the lock, by the last caller using it */
    {
        lock_guard<mutex> guard(handlesLock);
        auto it = handles.find(handle);
        if (it != handles.end()) {
            closing = it->second.aln;
            handles.erase(it);
        }
    }
    if (!closing) {
        report("halClose error on handle: " + to_string(handle) + ": not found", errStr);
        return -1;
    }
    return 0;
}

extern "C" int hal3bv_close_genome(int handle, const char *genomeName, char **errStr) {
    try {
        shared_ptr<const Alignment> aln = alignmentOf(handle);
        if (!aln->genome(genomeName))
            throw runtime_error("genome with name " + string(genomeName) + " not found in alignment with handle " +
                                to_string(handle));
        return 0;
    } catch (exception &e) {
        report("halCloseGenome: " + string(e.what()), errStr);
    } catch (...) {
        report("halCloseGenome: unknown exception", errStr);
    }
    return -1;
}

extern "C" struct hal_species_t *hal3bv_get_species(int handle, char **errStr) {
    hal_species_t *head = nullptr;
    try {
        shared_ptr<const Alignment> aln = alignmentOf(handle);
        hal_species_t *prev = nullptr;
        /* breadth first from the root, children in order */
        deque<const Genome *> queue;
        if (aln->root()) queue.push_back(aln->root());
        while (!queue.empty()) {
            const Genome *g = queue.front();
            queue.pop_front();
            hal_species_t *cur = speciesOf(*aln, g);
            if (!head) {
                head = cur;
            } else {
                prev->next = cur;
            }
            prev = cur;
            for (const Genome *c : g->children()) queue.push_back(c);
        }
        return head;
    } catch (exception &e) {
        report("halGetSpecies: " + string(e.what()), errStr);
    } catch (...) {
        report("halGetSpecies: unknown exception", errStr);
    }
    freeSpecies(head);
    return nullptr;
}

extern "C" struct hal_species_t *hal3bv_get_coalescence_limits(int handle, const char *qSpecies, const char *tSpecies,
                                                               char **errStr) {
    hal_species_t *head = nullptr;
    try {
        shared_ptr<const Alignment> aln = alignmentOf(handle);
        const Genome *q = needGenome(*aln, qSpecies, handle, "Query species");
        const Genome *t = needGenome(*aln, tSpecies, handle, "Reference species");
        hal_species_t *prev = nullptr;
        /* the lowest common ancestor and its ancestors, to the root */
        for (const Genome *g = lowestCommonAncestor(q, t); g; g = g->parent()) {
            hal_species_t *cur = speciesOf(*aln, g);
            if (!head) {
                head = cur;
            } else {
                prev->next = cur;
            }
            prev = cur;
        }
        return head;
    } catch (exception &e) {
        report("halGetPossibleCoalescenceLimits: " + string(e.what()), errStr);
    } catch (...) {
        report("halGetPossibleCoalescenceLimits: unknown exception", errStr);
    }
    freeSpecies(head);
    return nullptr;
}

extern "C" struct hal_chromosome_t *hal3bv_get_chroms(int handle, const char *speciesName, char **errStr) {
    hal_chromosome_t *head = nullptr;
    try {
        shared_ptr<const Alignment> aln = alignmentOf(handle);
        const Genome *g = aln->genome(speciesName);
        if (!g)
            throw runtime_error("species with name " + string(speciesName) + " not found in alignment with handle " +
                                to_string(handle));
        hal_chromosome_t *prev = nullptr;
        for (uint32_t i = 0; i < g->numSequences(); i++) {
            hal_chromosome_t *cur = allocZeroed<hal_chromosome_t>();
            if (!head) {
                head = cur;
            } else {
                prev->next = cur;
            }
            prev = cur;
            cur->name = copyString(g->sequenceName(i));
            cur->length = g->sequenceLength(i);
        }
        return head;
    } catch (exception &e) {
        report("halGetChroms: " + string(e.what()), errStr);
    } catch (...) {
        report("halGetChroms: unknown exception", errStr);
    }
    freeChroms(head);
    return nullptr;
}

extern "C" char *hal3bv_get_dna(int handle, const char *speciesName, const char *chromName, hal_int_t start, hal_int_t end,
                                char **errStr) {
    try {
        shared_ptr<const Alignment> aln = alignmentOf(handle);
        const Genome *g = aln->genome(speciesName);
        if (!g)
            throw runtime_error("species with name " + string(speciesName) + " not found in alignment with handle " +
                                to_string(handle));
        int64_t seq = g->findSequence(chromName);
        if (seq < 0) throw runtime_error("chromosome with name " + string(chromName) + " not found in species " + speciesName);
        int64_t len = g->sequenceLength((uint32_t)seq);
        if (start < 0 || start > end || end > len)
            throw runtime_error("specified range [" + to_string(start) + "," + to_string(end) + ") is invalid for chromsome " +
                                chromName + " in species " + speciesName + " which is of length " + to_string(len));
        DnaReader dna(*aln);
        string buffer;
        dna.fetch(g, (uint32_t)seq, start, end, buffer);
        return copyString(buffer);
    } catch (exception &e) {
        report("halGetDna: " + string(e.what()), errStr);
    } catch (...) {
        report("halGetDna: unknown exception", errStr);
    }
    return nullptr;
}

extern "C" hal_int_t hal3bv_get_max_lod_query_length(int handle, char **errStr) {
    try {
        alignmentOf(handle);
        /* as LodManager for a single file: no level of detail caps a query */
        return (hal_int_t)(numeric_limits<int64_t>::max() - 1);
    } catch (exception &e) {
        report("halGetMaxLODQueryLength: " + string(e.what()), errStr);
    } catch (...) {
        report("halGetMaxLODQueryLength: unknown exception", errStr);
    }
    return -1;
}

extern "C" struct hal_metadata_t *hal3bv_get_genome_metadata(int handle, const char *genomeName, char **errStr) {
    hal_metadata_t *head = nullptr;
    try {
        shared_ptr<const Alignment> aln = alignmentOf(handle);
        const Genome *g = aln->genome(genomeName);
        if (!g) throw runtime_error("Genome " + string(genomeName) + " not found in alignment");
        /* the genome's metadata, as HAL's MetaData map: sorted by key */
        map<string, string> meta;
        lmap_file *f = g->hgn();
        const string prefix = "hal.meta.";
        for (uint32_t i = 0; i < lmap_meta_count(f); i++) {
            const char *k, *v;
            if (lmap_meta_at(f, i, &k, &v) == 0 && !strncmp(k, prefix.c_str(), prefix.size())) meta[k + prefix.size()] = v;
        }
        hal_metadata_t *prev = nullptr;
        for (const auto &kv : meta) {
            hal_metadata_t *cur = allocZeroed<hal_metadata_t>();
            if (!head) {
                head = cur;
            } else {
                prev->next = cur;
            }
            prev = cur;
            cur->key = copyString(kv.first);
            cur->value = copyString(kv.second);
        }
        return head;
    } catch (exception &e) {
        report("halGetGenomeMetadata: " + string(e.what()), errStr);
    } catch (...) {
        report("halGetGenomeMetadata: unknown exception", errStr);
    }
    freeMetadata(head);
    return nullptr;
}

extern "C" struct hal_block_results_t *hal3bv_get_blocks(int handle, const char *qSpecies, const char *tSpecies,
                                                         const char *tChrom, hal_int_t tStart, hal_int_t tEnd,
                                                         hal_int_t tReversed, hal_seqmode_type_t seqMode,
                                                         hal_dup_type_t dupMode, int mapBackAdjacencies,
                                                         const char *coalescenceLimitName, char **errStr) {
    (void)mapBackAdjacencies;   /* not yet */
    try {
        if (tEnd - tStart < 0) {
            report("halGetBlocksInTargetRange invalid query range [" + to_string(tStart) + "," + to_string(tEnd) + ")",
                   errStr);
            return nullptr;
        }
        if (tReversed != 0 && mapBackAdjacencies != 0) {
            report("halGetBlocksInTargetRange tReversed can only be set when mapBackAdjacencies is 0", errStr);
            return nullptr;
        }
        if (tReversed != 0 && dupMode == HAL_QUERY_AND_TARGET_DUPS) {
            report("tReversed cannot be set in conjunction with dupMode=HAL_QUERY_AND_TARGET_DUPS", errStr);
            return nullptr;
        }
        /* every format 3 query is exact (level 0), so LOD0 sequence is always there */
        bool getDna = seqMode != HAL_NO_SEQUENCE;

        shared_ptr<const Alignment> aln = alignmentOf(handle);
        const Genome *q = needGenome(*aln, qSpecies, handle, "Query species");
        const Genome *t = needGenome(*aln, tSpecies, handle, "Reference species");
        int64_t tSeq = t->findSequence(tChrom);
        if (tSeq < 0) throw runtime_error("Unable to locate sequence " + string(tChrom) + " in genome " + tSpecies);

        const int64_t seqStart = t->sequenceStart((uint32_t)tSeq), seqLen = t->sequenceLength((uint32_t)tSeq);
        int64_t myEnd = tEnd > 0 ? tEnd : seqLen;
        int64_t absStart = seqStart + tStart, absEnd = seqStart + myEnd - 1;
        if (absStart > absEnd) {
            report("halGetBlocksInTargetRange invalid range", errStr);
            return nullptr;
        }
        if (absEnd > seqStart + seqLen - 1) {
            report("halGetBlocksInTargetRange target end position outside of target sequence", errStr);
            return nullptr;
        }

        /* readBlocks: a self-alignment track reaches back to the root for paralogies;
         * otherwise the named limit, or the lowest common ancestor */
        const Genome *limit = nullptr;
        if (q == t && !coalescenceLimitName) {
            limit = aln->root();
        } else if (coalescenceLimitName) {
            limit = aln->genome(coalescenceLimitName);
            if (!limit) throw runtime_error("Could not find coalescence limit " + string(coalescenceLimitName) + " in alignment");
        }
        return readBlocks(*aln, t, (uint32_t)tSeq, absStart, absEnd, tReversed != 0, q, getDna, dupMode != HAL_NO_DUPS,
                          dupMode == HAL_QUERY_AND_TARGET_DUPS, limit);
    } catch (exception &e) {
        report("halGetBlocksInTargetRange error reading blocks: " + string(e.what()), errStr);
    } catch (...) {
        report("halGetBlocksInTargetRange error reading blocks: unknown exception", errStr);
    }
    return nullptr;
}
