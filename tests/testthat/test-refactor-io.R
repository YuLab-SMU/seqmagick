## Regression tests for FASTA I/O, compression and the new seq_read/seq_write API.
## Offline only: every test uses its own tempfile(s) and cleans up via on.exit().

.rf_write_bz2 <- function(lines, path) {
    con <- bzfile(path, "wb")
    on.exit(close(con))
    writeLines(lines, con)
    path
}

test_that("fa_write/fa_read round-trip an unnamed BStringSet without bare header lines", {
    f <- tempfile(fileext = ".fa")
    on.exit(unlink(f), add = TRUE)
    x <- Biostrings::BStringSet(c("ACGT", "TTTT"))

    fa_write(x, f)

    txt <- readLines(f)
    hdr <- grep("^>", txt, value = TRUE)
    expect_true(length(hdr) >= 2L)
    expect_false(any(grepl("^>$", txt)), info = "no header-only line is allowed")
    expect_true(all(nzchar(sub("^>", "", hdr))))

    y <- fa_read(f)
    expect_length(y, 2L)
    expect_identical(unname(as.character(y)), c("ACGT", "TTTT"))
    ## new convention: seq1/seq2; otherwise at least two valid, non-empty names
    expect_true(
        identical(names(y), c("seq1", "seq2")) ||
            (length(names(y)) == 2L &&
                 all(!is.na(names(y))) && all(nzchar(names(y))))
    )
})

test_that("fa_write/fa_read round-trip across .gz/.bz2/.xz keeping names and sequences", {
    x <- Biostrings::BStringSet(c(a = "ACGTACGT", b = "TTTTGGGG", c = "ACGTNNNN"))
    files <- character(0)
    on.exit(unlink(files), add = TRUE)

    for (ext in c(".fa", ".fa.gz", ".fa.bz2", ".fa.xz")) {
        f <- tempfile(fileext = ext)
        files <- c(files, f)
        fa_write(x, f)
        y <- fa_read(f)
        expect_identical(names(y), names(x), info = ext)
        expect_identical(as.character(y), as.character(x), info = ext)
    }
})

test_that("fa_filter, fa_combine and fa_to_* work on bz2-compressed fasta", {
    f1 <- tempfile(fileext = ".fa.bz2")
    f2 <- tempfile(fileext = ".fa.bz2")
    out <- tempfile(fileext = ".fa")
    out2 <- tempfile(fileext = ".fa")
    on.exit(unlink(c(f1, f2, out, out2)), add = TRUE)

    .rf_write_bz2(c(">s1", "ACGTACGT", ">s2", "TTTTGGGG"), f1)
    .rf_write_bz2(c(">s3", "CCCCAAAA"), f2)
    expect_identical(names(fa_read(f1)), c("s1", "s2"))

    z <- fa_filter(f1, pattern = "s2", by = "description")
    expect_s4_class(z, "XStringSet")
    expect_identical(names(z), "s2")

    z2 <- fa_filter(f1, pattern = "s1", by = "description", outfile = out)
    expect_identical(names(z2), "s1")
    expect_identical(names(fa_read(out)), "s1")

    comb <- fa_combine(f1, f2)
    expect_length(comb, 3L)
    expect_identical(names(comb), c("s1", "s2", "s3"))

    fa_to_interleaved(f1, out)
    expect_identical(unname(as.character(fa_read(out))), c("ACGTACGT", "TTTTGGGG"))
    fa_to_sequential(f1, out2)
    expect_identical(unname(as.character(fa_read(out2))), c("ACGTACGT", "TTTTGGGG"))
})

test_that("seq_write/seq_read auto-detect FASTA and PHYLIP from the extension", {
    aln <- Biostrings::DNAStringSet(c(s1 = "ACGTACGTAC", s2 = "ACGTTCGTAC"))
    fa <- tempfile(fileext = ".fa")
    phy <- tempfile(fileext = ".phy")
    on.exit(unlink(c(fa, phy)), add = TRUE)

    seq_write(aln, fa)
    expect_true(grepl("^>", readLines(fa)[1]))
    y <- seq_read(fa)
    expect_s4_class(y, "DNAStringSet")
    expect_identical(as.character(y), as.character(aln))

    seq_write(aln, phy)
    expect_true(grepl("^2\\s", readLines(phy)[1]))
    z <- seq_read(phy)
    expect_s4_class(z, "DNAStringSet")
    expect_identical(as.character(z), as.character(aln))
    expect_identical(as.character(phy_read(phy)), as.character(aln))
})

test_that("seq_read handles gzip/bzip2/xz compressed FASTA", {
    x <- Biostrings::DNAStringSet(c(s1 = "ACGT", s2 = "TTTT"))
    files <- character(0)
    on.exit(unlink(files), add = TRUE)

    for (ext in c(".fa.gz", ".fa.bz2", ".fa.xz")) {
        f <- tempfile(fileext = ext)
        files <- c(files, f)
        fa_write(x, f)
        y <- seq_read(f)
        expect_s4_class(y, "DNAStringSet")
        expect_identical(as.character(y), as.character(x), info = ext)
    }
})
