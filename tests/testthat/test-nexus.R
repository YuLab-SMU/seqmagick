## Regression tests for NEXUS sequence-matrix reading (not trees).
## All temp files are cleaned up via on.exit(); the treeio fixture is read-only.

.nx_test_write <- function(lines, ext = ".nex") {
    f <- tempfile(fileext = ext)
    writeLines(lines, f)
    f
}

test_that("nexus_read reads treeio's HyPhy NEXUS sequence file", {
    f <- "/home/wang/data/source/ggtree_family/treeio/inst/extdata/HYPHY/ancseq.nex"
    skip_if(!file.exists(f), "treeio HyPhy fixture not available")

    y <- nexus_read(f)
    expect_s4_class(y, "DNAStringSet")
    expect_length(y, 13L)
    expect_identical(names(y), c("Node1", "Node2", "Node3", "Node4", "Node5",
                                 "Node12", "Node13", "Node15", "Node18",
                                 "Node20", "Node22", "Node24", "Node26"))
    expect_identical(Biostrings::width(y), rep(2148L, 13L))

    ## every sequence must be exactly the corresponding raw MATRIX line
    raw <- readLines(f, warn = FALSE)
    i <- grep("^\\s*MATRIX\\b", raw, ignore.case = TRUE)[1L]
    ends <- grep("^\\s*END\\s*;", raw)
    j <- ends[ends > i][1L]
    seq_lines <- raw[(i + 1L):(j - 1L)]
    seq_lines <- seq_lines[nzchar(trimws(seq_lines))]
    seq_lines <- gsub(";\\s*$", "", seq_lines)
    seq_lines <- gsub("\\s+", "", seq_lines)
    expect_identical(unname(as.character(y)), unname(seq_lines))
})

test_that("nexus_read handles TAXLABELS, quotes, comments, interleaving, MATCHCHAR and MISSING", {
    f <- .nx_test_write(c(
        "#NEXUS",
        "[ a comment",
        "  spanning several lines ]",
        "BEGIN TAXA;",
        "DIMENSIONS NTAX = 3;",
        "TAXLABELS 'seq one' \"seq two\" seq3 ;",
        "END;",
        "BEGIN CHARACTERS;",
        "DIMENSIONS NCHAR = 12;",
        "FORMAT DATATYPE = DNA GAP=- MISSING=? MATCHCHAR=. INTERLEAVE=YES;",
        "MATRIX",
        "[matrix comment]",
        "'seq one' ACGT-A",
        "\"seq two\" TTTTTT",
        "seq3      GGGGGG",
        "",
        "'seq one' CGTAN?",
        "\"seq two\" ....CC",
        "seq3      CCCCCC",
        ";",
        "END;",
        "BEGIN TREES;",
        "TREE t = (a,b,c);",
        "END;"
    ))
    on.exit(unlink(f), add = TRUE)

    y <- nexus_read(f)
    expect_s4_class(y, "DNAStringSet")
    expect_identical(names(y), c("seq one", "seq two", "seq3"))
    expect_identical(as.character(y), c(
        `seq one` = "ACGT-ACGTANN",
        `seq two` = "TTTTTTCGTACC",
        seq3 = "GGGGGGCCCCCC"
    ))
    ## TREES block was ignored: still three sequences, in TAXLABELS order
    expect_equal(Biostrings::width(y), rep(12L, 3L))
})

test_that("seq_read auto-detects NEXUS, reads .gz and honours format/type", {
    lines <- c(
        "#NEXUS",
        "BEGIN DATA;",
        "DIMENSIONS NCHAR=8 NTAX=2;",
        "FORMAT DATATYPE=DNA;",
        "MATRIX",
        "alpha ACGTACGT",
        "beta  TTTTGGGG",
        ";",
        "END;"
    )
    f <- .nx_test_write(lines, ".nex")
    gz <- paste0(f, ".gz")
    on.exit(unlink(c(f, gz)), add = TRUE)
    con <- gzfile(gz, "wb")
    writeLines(lines, con)
    close(con)

    expected <- c(alpha = "ACGTACGT", beta = "TTTTGGGG")
    y <- nexus_read(f)
    expect_identical(as.character(y), expected)
    expect_s4_class(y, "DNAStringSet")

    expect_identical(as.character(seq_read(f)), expected)
    expect_identical(as.character(seq_read(gz)), expected)
    expect_identical(as.character(seq_read(f, format = "nxs")), expected)
    expect_identical(as.character(seq_read(f, format = "nex")), expected)
    expect_identical(as.character(nexus_read(f, type = "auto")), expected)
    expect_identical(as.character(nexus_read(f, type = "DNA")), expected)
    expect_s4_class(nexus_read(f, type = "unknown"), "BStringSet")
})

test_that("nexus_read concatenates wrapped sequence lines (non-interleaved)", {
    f <- .nx_test_write(c(
        "#NEXUS",
        "BEGIN TAXA;",
        "DIMENSIONS NTAX=2;",
        "TAXLABELS a b;",
        "END;",
        "BEGIN CHARACTERS;",
        "DIMENSIONS NCHAR=12;",
        "FORMAT DATATYPE=DNA;",
        "MATRIX",
        "a ACGTAC",
        "  GTACGT",
        "b TTTTTT",
        "  GGGGGG",
        ";",
        "END;"
    ))
    on.exit(unlink(f), add = TRUE)

    y <- nexus_read(f)
    expect_identical(as.character(y), c(a = "ACGTACGTACGT", b = "TTTTTTGGGGGG"))
})

test_that("nexus_read supports NOLABELS interleaved matrices without TAXLABELS", {
    f <- .nx_test_write(c(
        "#NEXUS",
        "BEGIN CHARACTERS;",
        "DIMENSIONS NTAX=2 NCHAR=8;",
        "FORMAT DATATYPE=DNA NOLABELS INTERLEAVE=YES;",
        "MATRIX",
        "ACGT",
        "TTTT",
        "ACGT",
        "GGGG",
        ";",
        "END;"
    ))
    on.exit(unlink(f), add = TRUE)

    y <- nexus_read(f)
    expect_identical(names(y), c("seq1", "seq2"))
    expect_identical(as.character(y), c(seq1 = "ACGTACGT", seq2 = "TTTTGGGG"))
})

test_that("nexus_read keeps brackets inside quoted labels and unescapes ''", {
    f <- .nx_test_write(c(
        "#NEXUS",
        "BEGIN TAXA;",
        "TAXLABELS 'a[b' 'it''s' 'x y';",
        "END;",
        "BEGIN CHARACTERS;",
        "FORMAT DATATYPE=DNA;",
        "MATRIX",
        "'a[b' ACGT",
        "'it''s' TTTT",
        "'x y' CCCC",
        ";",
        "END;"
    ))
    on.exit(unlink(f), add = TRUE)

    y <- nexus_read(f)
    expect_identical(names(y), c("a[b", "it's", "x y"))
    expect_identical(as.character(y), c(`a[b` = "ACGT", `it's` = "TTTT", `x y` = "CCCC"))
})

test_that("nexus_read errors clearly on a tree-only NEXUS file", {
    f <- .nx_test_write(c("#NEXUS", "BEGIN TREES;", "TREE t = (a,b);", "END;"))
    on.exit(unlink(f), add = TRUE)

    expect_error(nexus_read(f), "TREES block.*treeio|treeio.*TREES|no sequence matrix")
})

test_that("nexus_read reports NCHAR and NTAX mismatches", {
    f1 <- .nx_test_write(c(
        "#NEXUS", "BEGIN CHARACTERS;", "DIMENSIONS NTAX=1 NCHAR=6;",
        "FORMAT DATATYPE=DNA;", "MATRIX", "s1 ACGT", ";", "END;"
    ))
    f2 <- .nx_test_write(c(
        "#NEXUS", "BEGIN CHARACTERS;", "DIMENSIONS NTAX=1;",
        "FORMAT DATATYPE=DNA;", "MATRIX", "a ACGT", "b TTTT", ";", "END;"
    ))
    on.exit(unlink(c(f1, f2)), add = TRUE)

    expect_error(nexus_read(f1), "length mismatch")
    expect_error(nexus_read(f2), "taxa count mismatch")
})

test_that("nexus_write/nexus_read round-trip DNA sequential and interleaved", {
    x <- Biostrings::DNAStringSet(c(
        "seq one" = "ACGT-ACGTACG",
        "it's" = "TTTTT---TTTT",
        "00123" = "GGGGGGGGGGGG"
    ))
    f_seq <- tempfile(fileext = ".nex")
    f_int <- tempfile(fileext = ".nex")
    f_gz <- paste0(f_seq, ".gz")
    on.exit(unlink(c(f_seq, f_int, f_gz)), add = TRUE)

    nexus_write(x, f_seq)
    expect_true(grepl("^#NEXUS", readLines(f_seq, n = 1)))
    y <- nexus_read(f_seq)
    expect_s4_class(y, "DNAStringSet")
    expect_identical(names(y), names(x))
    expect_identical(as.character(y), as.character(x))

    nexus_write(x, f_int, layout = "interleaved", width = 4)
    z <- nexus_read(f_int)
    expect_identical(names(z), names(x))
    expect_identical(as.character(z), as.character(x))

    nexus_write(x, f_gz, layout = "interleaved", width = 5)
    zz <- nexus_read(f_gz)
    expect_identical(names(zz), names(x))
    expect_identical(as.character(zz), as.character(x))
})

test_that("nexus_write preserves RNA, protein and BStringSet types", {
    rna <- Biostrings::RNAStringSet(c(r1 = "ACGUACGU", r2 = "UUUUGGGG"))
    aa <- Biostrings::AAStringSet(c(p1 = "MKV--L", p2 = "MKWNNL"))
    b <- Biostrings::BStringSet(c(s1 = "ACGT", s2 = "TTTT"))

    for (x in list(rna, aa, b)) {
        f <- tempfile(fileext = ".nex")
        on.exit(unlink(f), add = TRUE)
        nexus_write(x, f)
        y <- nexus_read(f)
        expect_s4_class(y, class(x)[1])
        expect_identical(as.character(y), as.character(x))
        expect_identical(names(y), names(x))
    }
})

test_that("seq_write and seq_read support NEXUS via auto extension and format", {
    x <- Biostrings::DNAStringSet(c(a = "ACGTACGTACGT", b = "TTTTGGGGCCCC"))
    f <- tempfile(fileext = ".nex")
    f2 <- tempfile(fileext = ".txt")
    on.exit(unlink(c(f, f2)), add = TRUE)

    seq_write(x, f)
    expect_true(grepl("^#NEXUS", readLines(f, n = 1)))
    y <- seq_read(f)
    expect_identical(as.character(y), as.character(x))
    expect_identical(names(y), names(x))

    seq_write(x, f, format = "nexus", layout = "interleaved", width = 6)
    y2 <- seq_read(f, format = "nexus")
    expect_identical(as.character(y2), as.character(x))

    ## explicit format on a non-.nex path
    seq_write(x, f2, format = "nexus")
    expect_true(grepl("^#NEXUS", readLines(f2, n = 1)))
    expect_identical(as.character(nexus_read(f2)), as.character(x))
})

test_that("nexus_write validates alignment, names, width and format", {
    unaln <- Biostrings::DNAStringSet(c(a = "ACGT", b = "ACG"))
    expect_error(nexus_write(unaln, tempfile(fileext = ".nex")), "equal width")

    dup <- Biostrings::DNAStringSet(c(a = "ACGT", b = "TTTT"))
    names(dup) <- c("a", "a")
    expect_error(nexus_write(dup, tempfile(fileext = ".nex")), "unique")

    x <- Biostrings::DNAStringSet(c(a = "ACGT", b = "TTTT"))
    expect_error(nexus_write(x, tempfile(fileext = ".nex"), width = 0), "positive")
    expect_error(seq_write(x, tempfile(fileext = ".nex"), format = "nexus",
                           layout = "bogus"), "arg")
    expect_error(seq_write(x, tempfile(), format = "clustal"), "supports only")
})
