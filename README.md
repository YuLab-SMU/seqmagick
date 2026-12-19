
<!-- README.md is generated from README.Rmd. Please edit that file -->

# seqmagick: Biological Sequence File Conversion and Manipulation Utilities

<!-- badges: start -->

[![CRAN_Status_Badge](https://www.r-pkg.org/badges/version/seqmagick)](https://cran.r-project.org/package=seqmagick)
[![CRAN_Download_Badge](https://cranlogs.r-pkg.org/badges/grand-total/seqmagick?color=green)](https://cran.r-project.org/package=seqmagick)
<!-- badges: end -->

Tools for reading, writing and manipulating biological sequences. A
unified interface (‘seq_read()’ and ‘seq_write()’) detects common file
formats, including ‘FASTA’, ‘PHYLIP’, ‘CLUSTAL’, ‘STOCKHOLM’, ‘MEGA’ and
‘GenBank’, supports sequential and interleaved layouts where applicable,
and transparently handles ‘gzip’, ‘bzip2’ and ‘xz’ compressed files.
Provides format conversion, sequence filtering and renaming, consensus
sequences from alignments, pairwise Hamming distances, and summaries of
sequence counts, lengths, GC content and ambiguous characters. Optional
utilities align sequences with ‘MUSCLE’ and convert BAM alignment files
into aligned sequences when the suggested Bioconductor packages are
installed. Nucleotide records can also be downloaded from ‘NCBI’ by
accession number.

## :writing_hand: Authors

YuLab@SMU <https://yulab-smu.top>

## :page_facing_up: Supported file formats

| Format                  | Read               | Write              |
|:------------------------|:-------------------|:-------------------|
| FASTA (.fas/.fa/.fasta) | :heavy_check_mark: | :heavy_check_mark: |
| PHYLIP (.phy)           | :heavy_check_mark: | :heavy_check_mark: |
| CLUSTAL (.clw)          | :heavy_check_mark: | \-                 |
| STOCKHOLM (.sth)        | :heavy_check_mark: | \-                 |
| MEGA (.meg)             | :heavy_check_mark: | \-                 |
| GenBank (.gb)           | :heavy_check_mark: | \-                 |
| NCBI (online)           | :heavy_check_mark: | \-                 |

Both sequential and interleaved layouts are supported for FASTA and
PHYLIP. Compressed files (`gzip`, `bzip2`, `xz`) are handled
transparently.

## :inbox_tray: Reading and writing

`seq_read()` provides a single entry point for all supported formats:
the format is detected from file content first (with the file extension
as a fallback) and compressed files are decompressed transparently.
`seq_write()` writes FASTA or PHYLIP based on the output extension. The
format-specific helpers (`fa_read()`, `phy_read()`, `clw_read()`,
`sth_read()`, `mega_read()`, `gb_read()`, and their `*_write()`
counterparts) remain available.

## :hammer: Installation

Install from CRAN:

``` r
install.packages("seqmagick")
```

Or grab the development version from GitHub:

``` r
if (!requireNamespace("remotes", quietly=TRUE))
    install.packages("remotes")
remotes::install_github("YuLab-SMU/seqmagick")
```

## :bulb: Quick Examples

``` r
library(seqmagick)

fas <- system.file("extdata/HA.fas", package = "seqmagick")
phy <- system.file("extdata/HA.phy", package = "seqmagick")

## read any supported format; format is detected from file content
x <- seq_read(fas)                 # FASTA
y <- seq_read(phy)                 # PHYLIP

## write FASTA/PHYLIP based on extension; gzip/bzip2/xz supported
seq_write(x[1:5], "sub.fa.gz")
seq_write(y, "out.phy", layout = "interleaved")

## a quick summary (counts, lengths, GC content, ambiguous characters)
fa_summary(x)

## sequence manipulation
bs_filter(x, 'ATGAAAGTAAAA', by='sequence')   # keep matching sequences

## renaming sequences via two-column mapping
map <- data.frame(old = names(x)[1:2],
                  new = c("HA_HK", "HA_BR"))
y <- bs_rename(x, map)

## consensus and Hamming distance on aligned sequences
aln <- Biostrings::BStringSet(c(s1 = "ACGT", s2 = "ACGA"))
consensus(aln)                    # "ACGW"
bs_hamming(aln)                   # 1

## format conversion (requires aligned sequences)
fas2phy("aln.fas", "aln.phy")
phy2fas("aln.phy", "aln.fas")

## download nucleotide records from NCBI
seqs <- ncbi_fa_read(acc = c("AB115403", "CY084969"))
```

For more details, please see the [online
vignette](https://CRAN.R-project.org/package=seqmagick).

If you use `seqmagick`, please cite:

> Yu G (2026). *seqmagick: Biological Sequence File Conversion and
> Manipulation Utilities*. R package version 0.2.0,
> <https://github.com/YuLab-SMU/seqmagick>.

<br>
