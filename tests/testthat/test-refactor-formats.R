## Regression tests for format readers/writers: FASTA type guessing, PHYLIP,
## CLUSTAL, STOCKHOLM, GenBank and MEGA. Offline only, tempfiles cleaned via on.exit().

.rf_write_lines <- function(lines, ext = ".txt") {
    f <- tempfile(fileext = ext)
    writeLines(lines, f)
    f
}

.rf_aln <- function(n = 85L, with_gap = TRUE) {
    s1 <- paste(rep(c("A", "C", "G", "T"), length.out = n), collapse = "")
    s2 <- paste(rep(c("T", "G", "C", "A"), length.out = n), collapse = "")
    if (with_gap) {
        s1 <- paste0(substr(s1, 1, 40), "---", substr(s1, 44, n))
        s2 <- paste0(substr(s2, 1, 50), "--", substr(s2, 53, n))
    }
    stopifnot(nchar(s1) == n, nchar(s2) == n)
    Biostrings::DNAStringSet(c(s1 = s1, s2 = s2))
}

test_that("guess_sequence_type rejects empty and header-only fasta files", {
    empty <- tempfile(fileext = ".fa")
    hdr <- tempfile(fileext = ".fa")
    on.exit(unlink(c(empty, hdr)), add = TRUE)
    file.create(empty)
    writeLines(">onlyheader", hdr)

    expect_error(seqmagick:::guess_sequence_type(empty))
    expect_error(seqmagick:::guess_sequence_type(hdr))
})

test_that("guess_sequence_type classifies DNA/RNA/AA strings and multi-line fasta", {
    expect_equal(seqmagick:::guess_sequence_type("ACGTAGCTAN"), "DNA")
    expect_equal(seqmagick:::guess_sequence_type("ACGUAGCUAN"), "RNA")
    expect_equal(seqmagick:::guess_sequence_type("MAEGKLVIWF"), "AA")

    f <- tempfile(fileext = ".fa")
    on.exit(unlink(f), add = TRUE)
    writeLines(c(">s1", "ACGTACGT", "ACGTACGT", ">s2", "TTTTTTTT"), f)
    expect_equal(seqmagick:::guess_sequence_type(f), "DNA")
    expect_s4_class(fa_read(f, type = "auto"), "DNAStringSet")
})

test_that("phylip interleaved round-trip preserves width and sequence exactly", {
    x <- .rf_aln(85L, with_gap = TRUE)
    f <- tempfile(fileext = ".phy")
    on.exit(unlink(f), add = TRUE)

    phy_write(x, f, type = "interleaved")
    y <- phy_read(f)
    expect_identical(names(y), names(x))
    expect_identical(Biostrings::width(y), Biostrings::width(x))
    expect_identical(as.character(y), as.character(x))
})

test_that("phylip sequential round-trip preserves width and sequence exactly", {
    x <- .rf_aln(85L, with_gap = TRUE)
    f <- tempfile(fileext = ".phy")
    on.exit(unlink(f), add = TRUE)

    phy_write(x, f, type = "sequential")
    y <- phy_read(f)
    expect_identical(names(y), names(x))
    expect_identical(Biostrings::width(y), Biostrings::width(x))
    expect_identical(as.character(y), as.character(x))
})

test_that("phy_read parses interleaved phylip with unequal name widths", {
    s1a <- paste(rep("A", 50), collapse = "")
    s1b <- paste(rep("C", 35), collapse = "")
    s2a <- paste(rep("G", 50), collapse = "")
    s2b <- paste(rep("T", 35), collapse = "")
    lines <- c(
        "2 85",
        sprintf("%-10s%s", "s1", s1a),
        sprintf("%-10s%s", "longname", s2a),
        "",
        sprintf("%-10s%s", "", s1b),
        sprintf("%-10s%s", "", s2b)
    )
    f <- .rf_write_lines(lines, ".phy")
    on.exit(unlink(f), add = TRUE)

    y <- phy_read(f)
    expect_identical(names(y), c("s1", "longname"))
    expect_identical(as.character(y),
                     c(s1 = paste0(s1a, s1b), longname = paste0(s2a, s2b)))
})

test_that("phy_read reads gzip-compressed phylip", {
    x <- .rf_aln(85L, with_gap = FALSE)
    plain <- tempfile(fileext = ".phy")
    gz <- paste0(plain, ".gz")
    on.exit(unlink(c(plain, gz)), add = TRUE)

    phy_write(x, plain, type = "sequential")
    con <- gzfile(gz, "wb")
    writeLines(readLines(plain), con)
    close(con)

    y <- phy_read(gz)
    expect_identical(names(y), names(x))
    expect_identical(as.character(y), as.character(x))
})

test_that("phy_read ignores a trailing PHYLIP tree section", {
    x <- .rf_aln(85L, with_gap = TRUE)
    f_seq <- tempfile(fileext = ".phy")
    f_int <- tempfile(fileext = ".phy")
    on.exit(unlink(c(f_seq, f_int)), add = TRUE)

    phy_write(x, f_seq, type = "sequential")
    writeLines(c(readLines(f_seq), "1", "(s1,s2);"), f_seq)
    y_seq <- phy_read(f_seq)
    expect_identical(as.character(y_seq), as.character(x))
    expect_identical(names(y_seq), names(x))

    phy_write(x, f_int, type = "interleaved")
    writeLines(c(readLines(f_int), "1", "(s1,s2);"), f_int)
    y_int <- phy_read(f_int)
    expect_identical(as.character(y_int), as.character(x))
    expect_identical(names(y_int), names(x))
})

test_that("clw_read collapses multi-block CLUSTAL records", {
    f <- .rf_write_lines(c(
        "CLUSTAL W(1.83) multiple sequence alignment",
        "",
        "s1      ACGTAC",
        "s2      ACGTTC",
        "          ** **",
        "",
        "s1      GTACGT",
        "s2      GTTACT"
    ), ".aln")
    on.exit(unlink(f), add = TRUE)

    y <- clw_read(f)
    expect_s4_class(y, "XStringSet")
    expect_identical(names(y), c("s1", "s2"))
    expect_identical(as.character(y),
                     c(s1 = "ACGTACGTACGT", s2 = "ACGTTCGTTACT"))
})

test_that("sth_read collapses repeated names across STOCKHOLM blocks, in order", {
    f <- .rf_write_lines(c(
        "# STOCKHOLM 1.0",
        "#=GS s2 DE example",
        "#=GS s1 DE example",
        "s2         ACGTAC",
        "s1         TTTGGG",
        "",
        "s2         GTACGT",
        "s1         CCCAAA",
        "//"
    ), ".sth")
    on.exit(unlink(f), add = TRUE)

    y <- sth_read(f)
    expect_identical(names(y), c("s2", "s1"))
    expect_identical(as.character(y),
                     c(s2 = "ACGTACGTACGT", s1 = "TTTGGGCCCAAA"))
})

test_that("sth_read reads STOCKHOLM without #=GS annotation lines", {
    f <- .rf_write_lines(c(
        "# STOCKHOLM 1.0",
        "s2         ACGTAC",
        "s1         TTTGGG",
        "//"
    ), ".sth")
    on.exit(unlink(f), add = TRUE)

    y <- sth_read(f)
    expect_length(y, 2L)
    expect_identical(names(y), c("s2", "s1"))
    expect_identical(as.character(y), c(s2 = "ACGTAC", s1 = "TTTGGG"))
})

test_that("seq_read detects STOCKHOLM by content when extension is unknown", {
    f <- .rf_write_lines(c(
        "# STOCKHOLM 1.0",
        "s1         ACGT",
        "s2         TTTT",
        "//"
    ), ".txt")
    on.exit(unlink(f), add = TRUE)

    y <- seq_read(f)
    expect_identical(names(y), c("s1", "s2"))
    expect_identical(as.character(y), c(s1 = "ACGT", s2 = "TTTT"))
})

test_that("gb_read reads the bundled GenBank record", {
    f <- system.file("extdata/AB115403.gb", package = "seqmagick")
    expect_true(file.exists(f))
    y <- gb_read(f)
    expect_length(y, 1L)
    expect_equal(Biostrings::width(y), 561)
    expect_true(grepl("AB115403", names(y)))
})

test_that("gb_read errors on a malformed record without SOURCE/ORIGIN", {
    f <- .rf_write_lines(c("LOCUS       BAD", "DEFINITION  no source or origin"), ".gb")
    on.exit(unlink(f), add = TRUE)
    expect_error(gb_read(f))
})

test_that("mega_read restores '.' from the first sequence (uppercase Identical)", {
    f <- .rf_write_lines(c(
        "#MEGA",
        "!Format DataType=DNA Identical=.;",
        "#s1",
        "ACGTACGT",
        "#s2",
        "....T..."
    ), ".meg")
    on.exit(unlink(f), add = TRUE)

    y <- mega_read(f)
    expect_s4_class(y, "XStringSet")
    expect_identical(names(y), c("s1", "s2"))
    expect_identical(as.character(y), c(s1 = "ACGTACGT", s2 = "ACGTTCGT"))
})

test_that("mega_read handles a single record with Identical set", {
    f <- .rf_write_lines(c(
        "#MEGA",
        "!Format DataType=DNA Identical=.;",
        "#s1",
        "ACGTACGT"
    ), ".meg")
    on.exit(unlink(f), add = TRUE)

    y <- mega_read(f)
    expect_length(y, 1L)
    expect_identical(unname(as.character(y)), "ACGTACGT")
})

test_that("mega_read reads all bundled MEGA examples", {
    crab <- system.file("extdata/mega/Crab_rRNA.meg", package = "seqmagick")
    chlor <- system.file("extdata/mega/Chloroplast_Martin.meg", package = "seqmagick")
    dros <- system.file("extdata/mega/Drosophila_Adh.meg", package = "seqmagick")
    expect_true(all(file.exists(c(crab, chlor, dros))))

    y1 <- mega_read(crab)
    expect_true(length(y1) > 0)
    y2 <- mega_read(chlor)
    expect_true(length(y2) > 0)
    y3 <- mega_read(dros)
    expect_true(length(y3) > 0)

    for (y in list(y1, y2, y3)) {
        if (is.list(y)) {
            expect_true(all(vapply(y, function(z) methods::is(z, "XStringSet"), logical(1))))
        } else {
            expect_s4_class(y, "XStringSet")
        }
    }
})
