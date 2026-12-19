# seqmagick 0.2.0

+ add `ncbi_fetch()` for accession-based retrieval from NCBI via `rentrez`, supporting FASTA and GenBank formats and the `nuccore`/`protein` databases; `ncbi_fa_read()` and `download_genbank()` remain as compatible wrappers (2026-12-19, Sat)
+ add `as.dnabin()`, `as.aabin()` and `as_xstringset()` to convert between Biostrings `XStringSet` and `ape` `DNAbin`/`AAbin` objects, enabling bridge use with `treeio`/`ggtree` (2026-12-19, Sat)
+ `phy_read()` ignores trailing PHYLIP tree sections after the sequence matrix (2026-12-19, Sat)
+ add `nexus_read()` and `nexus_write()` for NEXUS sequence alignment blocks (`CHARACTERS`/`DATA`), supporting `NOLABELS`, interleaved matrices, comments, `MATCHCHAR` and `MISSING`; `seq_write()`/`seq_read()` support `.nex` files, and tree blocks are ignored (2026-12-19, Sat)
+ fix PHYLIP interleaved continuation parsing, IUPAC sequence type guessing, consensus on lowercase/protein input, `as_xstringset()` missing-data handling, `renameTXT()` compressed output, NEXUS label validation and `fa_write()`/`phy_write()` `layout` argument; warn when `X` is mapped to `N` for DNA/RNA or when space-containing PHYLIP names require fixed-column parsing (2026-12-19, Sat)
+ move the user guide from the package vignette to the treedata-book 2ed chapter "Sequence Data with seqmagick"; README updated accordingly (2026-12-19, Sat)
+ add `seq_read()` and `seq_write()` as unified entry points with automatic format detection (FASTA, PHYLIP, CLUSTAL, STOCKHOLM, MEGA and GenBank) and compressed I/O (2026-12-19, Sat)
+ extend transparent gzip/bzip2/xz support to all sequence readers/writers and helper functions (2026-12-19, Sat)
+ rewrite PHYLIP parser/writer to support variable-width names and preserve long interleaved alignments; fix round-trip data loss (2026-12-19, Sat)
+ fix STOCKHOLM parsing of multi-block sequences and files without `#=GS`; handle compressed CLUSTAL/STOCKHOLM/GenBank/MEGA input and clearer format errors (2026-12-19, Sat)
+ fix `bs_consensus()` crash when a base is absent or gaps are present; pass `type` through `consensus()` (2026-12-19, Sat)
+ `bs_hamming()` rejects unaligned input instead of silently recycling, vectorizes distance calculation and stays quiet in non-interactive sessions (2026-12-19, Sat)
+ fix `bs_filter()`/`fa_filter()` sequence matching and description errors; return an empty XStringSet when nothing matches (2026-12-19, Sat)
+ fix `get_id()` and `bs_rename()` handling of repeated whitespace and literal separators; keep leading-zero IDs in `fa_rename()`; fix `renameTXT()` output paths and connections (2026-12-19, Sat)
+ `replaceInside()` now preserves DNA/RNA/protein classes, supports compressed files, avoids overwriting input by default and runs in linear time (2026-12-19, Sat)
+ `seqlen()` preserves sequence names; `fa_summary()` uses vectorized counts, reports GC as `NA` for proteins and handles empty input (2026-12-19, Sat)
+ fix MEGA parsing of uppercase `Identical`, single sequences and sequence order; make NCBI downloads robust and remove the internal `yulab.utils:::` call (2026-12-19, Sat)
+ `bam2DNAStringSet2()` keeps reference names and checks suggested packages; `bs_aln()` handles alignment result conversion consistently (2026-12-19, Sat)
+ add regression tests for I/O, file formats and sequence operations; update documentation and README (2026-12-19, Sat)

# seqmagick 0.1.9

+ `fa_summary()` to summarize sequences (count, length range, GC content and ambiguous character proportion) (2026-08-27, Thu)
+ `fa_read()` and `fa_write()` support compressed files (.gz, .bz2, .xz) transparently (2026-08-27, Thu)
+ add testthat test suite covering reading/writing, format conversions, renaming and summaries (2026-08-27, Thu)
+ remove 'magrittr' dependency, use base pipe (`|>`) (2026-08-27, Thu)
+ `bs_rename()` and `fa_rename()` default to `sep=NULL` and `position=NULL`; unmatched names are kept unchanged (2026-08-27, Thu)
+ bug fix: keep original names for unmatched entries when both `sep` and `position` are set (2026-08-27, Thu)

# seqmagick 0.1.8

+ `ncbi_fa_read()` to download FASTA sequences by accession number and read them as sequence objects (2026-01-31, Sat)

# seqmagick 0.1.7

+ `clw_read()` and `sth_read()` to parse CLUSTAL and STOCKHOLM outputs (2023-12-19, Tue)
+ `mega_read()` to parse various file types of MEGA sequence alignment (2023-12-18, Mon)

# seqmagick 0.1.6

+ `gb_read()` to parse 'GenBank' file (2023-06-27, Tue)

# seqmagick 0.1.2

+ move muscle, GenomicAlignments, GenomicRanges, IRanges and Rsamtools from Imports to Suggests (2019-12-18, Wed)

# seqmagick 0.1.1

+ cran initial release (2019-12-17, Tue)

# seqmagick 0.0.9

+ add examples to function documentation (2019-12-11, Wed)
+ change default `type="auto"` for `fa_read` (2019-12-09, Mon)

# seqmagick 0.0.8

+ submit to CRAN (2019-12-03, Tue)

# seqmagick 0.0.7

+ bam2DNAStringSet function (2016-12-28, Wed)

# seqmagick 0.0.6

+ fix phy_read bug for sequential format (2016-12-14, Wed)

# seqmagick 0.0.5

+ replaceInside (2016-09-26, Mon)
+ download_genbank to download sequences from GenBank by accession number (2016-07-28, Thu)

# seqmagick 0.0.4

+ fa_rename & bs_rename (2016-07-22, Fri)

# seqmagick 0.0.3

+ phy_write, phy_read, fas2phy, phy2fas (2016-06-28, Tue)

# seqmagick 0.0.2

+ add vignette (2016-06-20, Mon)
+ bs_aln: sequence alignment (2016-06-20, Mon)
+ bs_hamming: hamming distance of sequences (2016-06-15, Wed)
+ bs_filter: sequence filter for BStringSet object (2016-06-15, Wed)

# seqmagick 0.0.1

+ fa_read: read FASTA file (2016-06-15, Wed)
+ consensus: consensus sequence of aligned FASTA sequences (2016-06-15, Wed)
+ fa_to_interleaved & fa_to_sequential: FASTA format conversion (2016-06-15, Wed)
+ fa_combine: combine 2 FASTA files (2016-06-15, Wed)
+ fa_filter: fasta filter (2016-06-09, Thu)
+ fa_write: output fasta file to interleaved or sequential format (2016-06-09, Thu)
