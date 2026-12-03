# Pairwise SVs from a HAL alignment, in SVbyEye

[SVbyEye](https://github.com/daewoooo/SVbyEye) (Porubsky et al. 2024,
[bioRxiv](https://doi.org/10.1101/2024.09.11.612418)) plots pairwise alignments from PAF. HAL
format 3's `hal paf` writes that PAF, with the `cg:Z` CIGAR SVbyEye needs, between any two
genomes of an alignment. `hal mutations` writes a branch's rearrangements and duplications as
BED, which `hal_svbyeye.R` draws as tracks under the alignment.

## Install

SVbyEye needs R 4.3 or later and a few Bioconductor packages. Put them in a library of their
own, so the default one is left alone:

```
export R_LIBS=~/R/svbyeye    # any directory; delete it to remove everything
mkdir -p $R_LIBS
Rscript -e 'options(repos = c(CRAN = "https://cloud.r-project.org"))
            install.packages(c("BiocManager", "remotes"))
            options(repos = BiocManager::repositories())
            remotes::install_github("daewoooo/SVbyEye@5866e7f", upgrade = "never")'
```

On Linux, CRAN builds every package from source, which takes a while. Posit's package manager
(packagemanager.posit.co) serves binaries for most distributions instead. Tested with R 4.3.3,
Bioconductor 3.18, SVbyEye 0.99.0 (commit 5866e7f).

## Usage

With `R_LIBS` set as above:

```
# PAF: query the first genome, target the second; --onlySequenceNames so names match the BED
hal paf ALN CHILD PARENT branch.paf --onlySequenceNames --threads 8   # a branch
hal paf ALN GENOME_A GENOME_B pair.paf --onlySequenceNames --threads 8  # any two genomes

# hal mutations tracks for a branch, BED in the child's coordinates
hal mutations ALN --genomes CHILD --rearrangements rearr.bed --duplications dups.bed

./hal_svbyeye.R branch branch.paf out.png CHILD_SEQ PARENT_SEQ rearr.bed dups.bed
./hal_svbyeye.R genome branch.paf out.png [MIN_LINE_BP] [N_TARGETS] [BINSIZE]
./hal_svbyeye.R chroms pair.paf out.png MIN_LINE_BP chr5,chr17
```

- **branch:** one child sequence against one parent sequence (`plotMiro`, coloured by
  strand). Under it, the rearrangement junctions and duplicated stretches `hal mutations`
  found on that child sequence, filled by type. The tracks include junctions with other parent
  sequences.
- **genome:** the `N_TARGETS` longest target sequences (default 24), with the query's lines of
  at least `MIN_LINE_BP` (default 100 kb), binned (`BINSIZE`, default 100 kb) and coloured by
  identity (`plotGenome`).
- **chroms:** the named target chromosomes, coloured by strand: SVs between two genomes.

## Notes

- A `hal paf` line joins blocks across gaps of up to `--maxGap` bases (default 100 kb), so
  `--maxGap` sets how much one line spans. `MIN_LINE_BP` keeps genome-scale plots readable.
- A reconstructed ancestor is often fragmented: the T2T apes' gorilla parent has 4,226
  sequences. Two complete genomes show chromosome-scale SVs better, through the tree with
  `hal paf`. For example, `chroms` on gorilla against hg38 chr5 and chr17 shows gorilla's
  t(5;17). Use branch views to check `hal mutations`' calls locally.
- Speed on the T2T apes (8 threads): `hal paf` gorilla to hg38 takes 26 s; `hal mutations`
  on the gorilla branch takes 29 s; a `genome` plot takes about 30 s in R.
- SVbyEye's "Install R package 'gtools'" message is about ordering chromosome names; gtools
  is optional.
