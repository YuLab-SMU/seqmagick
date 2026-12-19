
<!-- README.md is generated from README.Rmd. Please edit that file -->

# seqmagick: Biological Sequence File Conversion and Manipulation Utilities

<!-- badges: start -->

[![CRAN_Status_Badge](https://www.r-pkg.org/badges/version/seqmagick)](https://cran.r-project.org/package=seqmagick)
[![CRAN_Download_Badge](https://cranlogs.r-pkg.org/badges/grand-total/seqmagick?color=green)](https://cran.r-project.org/package=seqmagick)
<!-- badges: end -->

Tools for reading, writing and manipulating biological sequences. A
unified interface (‘seq_read()’ and ‘seq_write()’) detects common file
formats, including ‘FASTA’, ‘PHYLIP’, ‘CLUSTAL’, ‘STOCKHOLM’, ‘NEXUS’,
‘MEGA’ and ‘GenBank’, supports sequential and interleaved layouts where
applicable, and transparently handles ‘gzip’, ‘bzip2’ and ‘xz’
compressed files. Provides format conversion, sequence filtering and
renaming, consensus sequences from alignments, pairwise Hamming
distances, and summaries of sequence counts, lengths, GC content and
ambiguous characters. Optional utilities align sequences with ‘MUSCLE’
and convert BAM alignment files into aligned sequences when the
suggested Bioconductor packages are installed. Nucleotide and protein
records can be fetched from ‘NCBI’ with ‘rentrez’ by accession number,
and sequence objects can be converted to and from ‘ape’ ‘DNAbin’/‘AAbin’
objects.

## :writing_hand: Authors

YuLab@SMU <https://yulab-smu.top>

## :page_facing_up: Supported file formats

| Format                  | Read               | Write              |
|:------------------------|:-------------------|:-------------------|
| FASTA (.fas/.fa/.fasta) | :heavy_check_mark: | :heavy_check_mark: |
| PHYLIP (.phy)           | :heavy_check_mark: | :heavy_check_mark: |
| CLUSTAL (.clw)          | :heavy_check_mark: | \-                 |
| STOCKHOLM (.sth)        | :heavy_check_mark: | \-                 |
| NEXUS (.nex)            | :heavy_check_mark: | :heavy_check_mark: |
| MEGA (.meg)             | :heavy_check_mark: | \-                 |
| GenBank (.gb)           | :heavy_check_mark: | \-                 |
| NCBI (online)           | :heavy_check_mark: | \-                 |

Both sequential and interleaved layouts are supported for FASTA, PHYLIP
and NEXUS sequence blocks. Compressed files (`gzip`, `bzip2`, `xz`) are
handled transparently.

NEXUS support covers sequence alignment blocks (`CHARACTERS`/`DATA`)
only; NEXUS trees are handled by `treeio`. Likewise, `mega_read()` reads
MEGA sequence alignments, while `treeio::read.mega()` reads MEGA tree
output. HyPhy NEXUS sequences are parsed by `nexus_read()` and used by
`treeio::read.hyphy.seq()`.

## :inbox_tray: Reading and writing

`seq_read()` is the single entry point for supported formats. The format
is detected from file content first, with the file extension as a
fallback, and compressed files are decompressed transparently:

``` r
x <- seq_read("input.fas")
y <- seq_read("alignment.phy")
z <- seq_read("alignment.nex")
```

`seq_write()` writes FASTA, PHYLIP or NEXUS according to the output
extension (`.phy`/`.phylip`, `.nex`/`.nxs`/`.nexus`, otherwise FASTA) or
an explicit `format=`. Use `layout="sequential"` or
`layout="interleaved"` where applicable:

``` r
aln <- Biostrings::DNAStringSet(c(s1 = "ACGT", s2 = "ACGA"))
seq_write(x, "out.fa.gz")
seq_write(aln, "out.phy", layout = "interleaved")
seq_write(aln, "out.nex")        # NEXUS sequence block
```

The format-specific helpers remain available: `fa_read()`, `fa_write()`,
`phy_read()`, `phy_write()`, `clw_read()`, `sth_read()`, `mega_read()`,
`gb_read()`, `nexus_read()`, `nexus_write()`, plus `fas2phy()`,
`phy2fas()`, `fa_to_interleaved()`, `fa_to_sequential()` and
`fa_combine()`.

Invalid nucleotide characters that can be handled safely are converted
with a warning (for example `X`/`?` are mapped to `N` in DNA/RNA input).
When a PHYLIP file has space-containing names and needs fixed-column
parsing, `phy_read()` warns; if the name/sequence boundary cannot be
determined reliably it gives a clear error.

## :test_tube: Sequence manipulation

- `bs_filter()` / `fa_filter()`: filter by description or sequence
  pattern; returns an empty `XStringSet` when nothing matches.
- `bs_rename()` / `fa_rename()`: rename sequences from a two-column
  mapping.
- `get_id()`: extract the token at a given position from description
  lines.
- `renameTXT()`: batch-rewrite description lines (supports compressed
  files).
- `replaceInside()`: replace characters inside a sequence while
  preserving terminal gaps; keeps DNA/RNA/protein classes and supports
  compressed I/O.
- `seqlen()`: sequence lengths after removing gaps, with names
  preserved.
- `fa_summary()`: number of sequences, length summary, GC content and
  ambiguous character proportion.
- `consensus()` / `bs_consensus()`: consensus sequence for aligned DNA
  sequences, including IUPAC ambiguity codes.
- `bs_hamming()`: pairwise Hamming distances between aligned sequences.
- `bs_aln()`: optional alignment with `muscle`.
- `bam2DNAStringSet()` / `bam2DNAStringSet2()`: convert BAM alignments
  to stacked sequences when the suggested Bioconductor packages are
  installed.

``` r
x <- fa_read(fas)
fa_summary(x)
bs_filter(x, "HA", by = "description")
bs_rename(x, mapping)
consensus(Biostrings::BStringSet(c(a = "ACGT", b = "ACGA")))  # "ACGW"
```

## :arrows_counterclockwise: Interoperability with ape and treeio

`seqmagick` uses Biostrings `XStringSet` objects internally.
`ape`/`treeio`/ `ggtree` use `DNAbin`/`AAbin` objects in `treedata`
slots. Explicit converters bridge the two worlds:

- `as.dnabin()` and `as.aabin()`: `XStringSet` → `ape::DNAbin` / `AAbin`
  (names, gaps and IUPAC codes preserved; protein/nucleotide mismatches
  raise clear errors).
- `as_xstringset()`: `ape::DNAbin` / `AAbin` / character input →
  `XStringSet`.

`treeio` imports `seqmagick` and uses `seq_read()` / `phy_read()` /
`nexus_read()` internally for its sequence-aware readers
(`read.fasta()`, `read.phylip.seq()`, `read.hyphy.seq()`), while keeping
its user-facing return types unchanged.

## :earth_africa: NCBI retrieval

`ncbi_fetch()` retrieves nucleotide or protein sequences by accession
number using `rentrez`:

``` r
seqs <- ncbi_fetch("AB115403", format = "fasta")
seqs <- ncbi_fetch("AB115403", format = "genbank")
```

`ncbi_fa_read()` and `download_genbank()` are kept as compatible
wrappers. NCBI request throttling and optional API keys are handled by
`rentrez` (`rentrez::set_entrez_key()`).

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

## write FASTA/PHYLIP/NEXUS based on extension
seq_write(x[1:5], "sub.fa.gz")
seq_write(y, "out.phy", layout = "interleaved")

## consensus and Hamming distance on aligned sequences
aln <- Biostrings::BStringSet(c(s1 = "ACGT", s2 = "ACGA"))
seq_write(aln, "out.nex")
consensus(aln)                    # "ACGW"
bs_hamming(aln)                   # 1

## a quick summary (counts, lengths, GC content, ambiguous characters)
fa_summary(x)

## sequence manipulation
bs_filter(x, "ATGAAAGTAAAA", by = "sequence")
map <- data.frame(old = names(x)[1:2], new = c("HA_HK", "HA_BR"))
y2 <- bs_rename(x, map)

## convert to ape / treeio format
dnabin <- as.dnabin(x[1:5])
x2 <- as_xstringset(dnabin)

## align and convert
## aln <- bs_aln(x[1:5])
## fas2phy("aln.fas", "aln.phy")
```

## :book: Documentation

For a complete tutorial, see the book chapter [Sequence Data with
seqmagick](https://yulab-smu.top/treedata-book-2ed/05_seqmagick.html) in
*Data Integration, Manipulation and Visualization of Phylogenetic
Trees*.

If you use `seqmagick`, please cite:

> Yu G (2026). *seqmagick: Biological Sequence File Conversion and
> Manipulation Utilities*. R package version 0.2.0.001,
> <https://github.com/YuLab-SMU/seqmagick>.

<br>
