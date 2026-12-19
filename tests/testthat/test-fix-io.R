## Regression tests for the reviewed I/O fixes:
##   (1) interleaved PHYLIP continuation indentation
##   (2) full IUPAC nucleotide alphabet in guess_sequence_type()
##   (3) '?' -> N conversion for DNA/RNA in as_xstringset()

.fix_write_phy <- function(lines) {
    f <- tempfile(fileext = ".phy")
    writeLines(lines, f)
    f
}

## -------------------------------------------------------------------------
## 1. phy_read: interleaved parsing must not depend on continuation indent
## -------------------------------------------------------------------------

test_that("phy_read parses interleaved continuation lines with no indent", {
    f <- .fix_write_phy(c(
        "2 8",
        "s1    ACGT",
        "s2    TGCA",
        "",
        "ACGT",
        "TGCA"
    ))
    on.exit(unlink(f), add = TRUE)

    y <- phy_read(f)
    expect_identical(names(y), c("s1", "s2"))
    expect_identical(as.character(y), c(s1 = "ACGTACGT", s2 = "TGCATGCA"))
})

test_that("phy_read parses interleaved continuation lines with one-space indent", {
    f <- .fix_write_phy(c(
        "2 8",
        "s1 ACGT",
        "s2 TGCA",
        "",
        " ACGT",
        " TGCA"
    ))
    on.exit(unlink(f), add = TRUE)

    y <- phy_read(f)
    expect_identical(names(y), c("s1", "s2"))
    expect_identical(as.character(y), c(s1 = "ACGTACGT", s2 = "TGCATGCA"))
})

test_that("phy_read strips grouping spaces inside first-block chunks", {
    f <- .fix_write_phy(c(
        "2 12",
        "s1  AC GT AC GT",
        "s2  TG CA TG CA",
        "",
        "ACGT",
        "TGCA"
    ))
    on.exit(unlink(f), add = TRUE)

    y <- phy_read(f)
    expect_identical(names(y), c("s1", "s2"))
    expect_identical(as.character(y),
                     c(s1 = "ACGTACGTACGT", s2 = "TGCATGCATGCA"))
})

test_that("phy_read round-trips the writer's two-block interleaved output", {
    x <- Biostrings::DNAStringSet(c(
        s1 = paste0(paste(rep("A", 50L), collapse = ""),
                    paste(rep("C", 35L), collapse = "")),
        s2 = paste0(paste(rep("G", 50L), collapse = ""),
                    paste(rep("T", 35L), collapse = ""))
    ))
    f <- tempfile(fileext = ".phy")
    on.exit(unlink(f), add = TRUE)

    phy_write(x, f, type = "interleaved")
    y <- phy_read(f)
    expect_identical(names(y), names(x))
    expect_identical(as.character(y), as.character(x))
})

test_that("phy_read ignores a trailing tree section in interleaved input", {
    f <- .fix_write_phy(c(
        "2 8",
        "s1 ACGT",
        "s2 TGCA",
        "",
        "ACGT",
        "TGCA",
        "",
        "1",
        "(s1:0.1,s2:0.1);"
    ))
    on.exit(unlink(f), add = TRUE)

    y <- phy_read(f)
    expect_identical(as.character(y), c(s1 = "ACGTACGT", s2 = "TGCATGCA"))
})

test_that("phy_read handles variable-width names in interleaved blocks", {
    s1a <- paste(rep("A", 50L), collapse = "")
    s1b <- paste(rep("C", 35L), collapse = "")
    s2a <- paste(rep("G", 50L), collapse = "")
    s2b <- paste(rep("T", 35L), collapse = "")
    f <- .fix_write_phy(c(
        "2 85",
        sprintf("%-10s%s", "s1", s1a),
        sprintf("%-10s%s", "longname", s2a),
        "",
        sprintf("%-10s%s", "", s1b),
        sprintf("%-10s%s", "", s2b)
    ))
    on.exit(unlink(f), add = TRUE)

    y <- phy_read(f)
    expect_identical(names(y), c("s1", "longname"))
    expect_identical(as.character(y),
                     c(s1 = paste0(s1a, s1b), longname = paste0(s2a, s2b)))
})

test_that("phy_read keeps space-containing names in interleaved blocks", {
    n1 <- "CY168567 A/Boston/YGA_01006/2012 2012/12/20 4 (HA)"
    n2 <- "CY053309 A/Brownsville/37OS/2009"
    s1a <- paste(rep("A", 50L), collapse = "")
    s1b <- paste(rep("C", 35L), collapse = "")
    s2a <- paste(rep("G", 50L), collapse = "")
    s2b <- paste(rep("T", 35L), collapse = "")
    nw <- max(nchar(c(n1, n2)))
    f <- .fix_write_phy(c(
        "2 85",
        sprintf("%-*s  %s", nw, n1, s1a),
        sprintf("%-*s  %s", nw, n2, s2a),
        "",
        paste0(strrep(" ", nw + 2L), s1b),
        paste0(strrep(" ", nw + 2L), s2b)
    ))
    on.exit(unlink(f), add = TRUE)

    expect_warning(y <- phy_read(f), "sequence names appear to contain spaces")
    expect_identical(names(y), c(n1, n2))
    expect_identical(unname(as.character(y)),
                     c(paste0(s1a, s1b), paste0(s2a, s2b)))
})

test_that("phy_read warns and errors when spaces + unindented continuation are ambiguous", {
    f <- .fix_write_phy(c(
        "2 8",
        "my seq1    ACGT",
        "my seq2    TGCA",
        "",
        "ACGT",
        "TGCA"
    ))
    on.exit(unlink(f), add = TRUE)

    expect_warning(expect_error(phy_read(f), "cannot determine sequence names"),
                   "sequence names appear to contain spaces")
})

## -------------------------------------------------------------------------
## 2. guess_sequence_type: full IUPAC nucleotide alphabet
## -------------------------------------------------------------------------

test_that("guess_sequence_type recognises IUPAC ambiguity codes as nucleic acid", {
    expect_equal(seqmagick:::guess_sequence_type("ACGTACGTNRY"), "DNA")
    expect_equal(seqmagick:::guess_sequence_type("ACGTRYKMS"), "DNA")
    expect_equal(seqmagick:::guess_sequence_type("NRYSWKMBDHV"), "DNA")
})

test_that("guess_sequence_type keeps the existing DNA/RNA/AA decisions", {
    expect_equal(seqmagick:::guess_sequence_type("ACGTAGCTAN"), "DNA")
    expect_equal(seqmagick:::guess_sequence_type("ACGUAGCUAN"), "RNA")
    expect_equal(seqmagick:::guess_sequence_type("MAEGKLVIWF"), "AA")
})

test_that("fa_read type='auto' returns DNAStringSet for IUPAC fasta", {
    f <- tempfile(fileext = ".fas")
    on.exit(unlink(f), add = TRUE)
    writeLines(c(">s1", "ACGTACGTNRY", ">s2", "ACGTRYKMS--"), f)

    y <- fa_read(f, type = "auto")
    expect_s4_class(y, "DNAStringSet")
    expect_identical(as.character(y), c(s1 = "ACGTACGTNRY", s2 = "ACGTRYKMS--"))
})

## -------------------------------------------------------------------------
## 3. as_xstringset: '?' -> N for DNA/RNA
## -------------------------------------------------------------------------

test_that("as_xstringset maps '?' to 'N' for DNAbin and keeps names", {
    skip_if_not_installed("ape")

    db <- ape::as.DNAbin(list(s1 = strsplit("ACGT?NRY-", "")[[1L]]))
    expect_warning(rt <- as_xstringset(db), "mapped '?' to 'N'", fixed = TRUE)
    expect_s4_class(rt, "DNAStringSet")
    expect_identical(names(rt), "s1")
    expect_identical(as.character(rt), c(s1 = "ACGTNNRY-"))

    ## existing vector form without '?' stays unchanged
    db2 <- ape::as.DNAbin(strsplit("ACGTNRY-", "")[[1L]])
    expect_identical(as.character(as_xstringset(db2)), "ACGTNRY-")
})

test_that("as_xstringset maps '?' to 'N' for character and RNA input", {
    expect_warning(rt <- as_xstringset(c(d = "ACGT?NRY")),
                   "mapped '?' to 'N'", fixed = TRUE)
    expect_s4_class(rt, "DNAStringSet")
    expect_identical(as.character(rt), c(d = "ACGTNNRY"))
    expect_identical(names(rt), "d")

    expect_warning(rna <- as_xstringset(c(r = "ACGU?NRY"), type = "RNA"),
                   "mapped '?' to 'N'", fixed = TRUE)
    expect_s4_class(rna, "RNAStringSet")
    expect_identical(as.character(rna), c(r = "ACGUNNRY"))
})

test_that("as_xstringset still maps '?' to 'X' for AAbin (names preserved)", {
    skip_if_not_installed("ape")

    ab <- as.aabin(c(p = "MA?E"))
    expect_warning(rt <- as_xstringset(ab), "mapped '?' to 'X'", fixed = TRUE)
    expect_s4_class(rt, "AAStringSet")
    expect_identical(as.character(rt), c(p = "MAXE"))
    expect_identical(names(rt), "p")
})

test_that("fa_read and as_xstringset map X to N with a warning", {
    f <- tempfile(fileext = ".fa")
    on.exit(unlink(f), add = TRUE)
    writeLines(c(">s1", "ACXGT"), f)

    expect_warning(x <- fa_read(f), "mapped 'X' to 'N'", fixed = TRUE)
    expect_s4_class(x, "DNAStringSet")
    expect_identical(unname(as.character(x)), "ACNGT")
    expect_identical(names(x), "s1")

    expect_warning(db <- as_xstringset(c(a = "ACXGT")),
                   "mapped 'X' to 'N'", fixed = TRUE)
    expect_identical(unname(as.character(db)), "ACNGT")

    ## file-derived N and BStringSet X have the same summary statistics
    sf <- suppressWarnings(fa_summary(f))
    so <- fa_summary(fa_read(f, type = "unknown"))
    expect_identical(sf, so)
})
