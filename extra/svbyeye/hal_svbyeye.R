#!/usr/bin/env Rscript
# HAL format 3 alignments in SVbyEye (github.com/daewoooo/SVbyEye, tested at 5866e7f).
# See README.md.
#
# Input is hal paf (PAF with cg:Z CIGARs; --onlySequenceNames so names match the BED) and,
# for a branch, hal mutations' BED files in the child's coordinates.  Three views:
#
#   hal_svbyeye.R branch PAF OUT.png QUERY_SEQ TARGET_SEQ [REARR.bed] [DUPS.bed]
#       one child sequence (query) against one parent sequence (target), hal mutations'
#       rearrangement junctions and duplicated stretches as tracks under it
#   hal_svbyeye.R genome PAF OUT.png [MIN_LINE_BP] [N_TARGETS] [BINSIZE]
#       every target sequence (the N longest) with the query's alignments, binned and
#       coloured by identity: genome scale
#   hal_svbyeye.R chroms PAF OUT.png MIN_LINE_BP CHROM[,CHROM...]
#       chosen target chromosomes, coloured by strand: SVs between two genomes
#
# R finds SVbyEye on its library path; set R_LIBS to the directory it was installed in.
suppressPackageStartupMessages({ library(SVbyEye); library(GenomicRanges); library(ggplot2) })

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) stop("usage: hal_svbyeye.R branch|genome|chroms PAF OUT.png ...")
mode <- args[1]
paf <- readPaf(paf.file = args[2], include.paf.tags = TRUE, restrict.paf.tags = "cg")
out <- args[3]
num <- function(i, default) if (length(args) >= i && nzchar(args[i])) as.numeric(args[i]) else default

# hal mutations BED (a #header, chrom start end type ...) for one child sequence
bedTrack <- function(path, seq) {
    t <- read.table(path, sep = "\t", comment.char = "#", stringsAsFactors = FALSE, quote = "")
    t <- t[t$V1 == seq, ]
    if (!nrow(t)) return(GRanges())
    makeGRangesFromDataFrame(data.frame(seqnames = t$V1, start = t$V2 + 1, end = pmax(t$V3, t$V2 + 1), type = t$V4),
                             keep.extra.columns = TRUE)
}

if (mode == "branch") {
    q <- args[4]; tg <- args[5]
    paf <- paf[paf$q.name == q & paf$t.name == tg, ]
    if (!nrow(paf)) stop("no PAF lines between ", q, " and ", tg)
    plt <- plotMiro(paf.table = paf, color.by = "direction", outline.alignments = TRUE, genomic.scale = "kbp")
    level <- 0.1
    for (i in 6:7) {
        if (length(args) < i) next
        gr <- bedTrack(args[i], q)
        if (length(gr)) plt <- addAnnotation(ggplot.obj = plt, annot.gr = gr, coordinate.space = "query", shape = "rectangle",
                                             fill.by = "type", annotation.level = level,
                                             annotation.label = if (i == 6) "rearrangements" else "duplications")
        level <- level + 0.1
    }
    ggsave(out, plt, width = 12, height = 5, dpi = 120)
} else if (mode == "genome") {
    paf <- filterPaf(paf.table = paf, min.mapq = 0, min.align.len = num(4, 1e5))
    # SVbyEye bins a line when it spans 2 bins of the query, but tiles it along the target,
    # and fails when that is shorter than one bin
    bin <- num(6, 1e5)
    odd <- paf$q.end - paf$q.start >= 2 * bin & paf$t.end - paf$t.start < bin
    if (any(odd)) message("leaving out ", sum(odd), " lines of at least 2 bins on the query but under 1 on the target")
    paf <- paf[!odd, ]
    sizes <- tapply(paf$t.len, paf$t.name, max)
    keep <- names(sort(sizes, decreasing = TRUE))[seq_len(min(length(sizes), num(5, 24)))]
    plt <- plotGenome(paf.table = paf, chromosomes = keep, genomic.scale = "Mbp", binsize = bin, color.by = "identity")
    ggsave(out, plt, width = 14, height = 2 + 0.45 * length(keep), dpi = 100, limitsize = FALSE)
} else if (mode == "chroms") {
    paf <- filterPaf(paf.table = paf, min.mapq = 0, min.align.len = num(4, 1e5))
    chroms <- strsplit(args[5], ",")[[1]]
    paf <- paf[paf$t.name %in% chroms, ]
    plt <- plotGenome(paf.table = paf, chromosomes = chroms, genomic.scale = "Mbp", color.by = "direction")
    ggsave(out, plt, width = 14, height = 2 + 1.6 * length(chroms), dpi = 100)
} else {
    stop("mode must be branch, genome or chroms")
}
cat("wrote", out, "\n")
