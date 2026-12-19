## Regression tests for the NEXUS matrix-label fix and the writer layout alias.
## All temp files are removed via on.exit().

.fixnex_write <- function(lines, ext = ".nex") {
    f <- tempfile(fileext = ext)
    writeLines(lines, f)
    f
}

test_that("NEXUS MATRIX label absent from TAXLABELS errors clearly", {
    f <- .fixnex_write(c(
        "#NEXUS",
        "BEGIN TAXA;",
        "DIMENSIONS NTAX=2;",
        "TAXLABELS a b;",
        "END;",
        "BEGIN CHARACTERS;",
        "DIMENSIONS NCHAR=4 NTAX=2;",
        "FORMAT DATATYPE=DNA;",
        "MATRIX",
        "x ACGT",
        "y TTTT",
        ";",
        "END;"
    ))
    on.exit(unlink(f), add = TRUE)

    ## must fail at assembly, not as a silent continuation / length mismatch
    expect_error(nexus_read(f), "unknown taxon label 'x'")
    expect_error(nexus_read(f), "TAXLABELS")
})

test_that("a labelled NEXUS MATRIX without a TAXA block is readable", {
    f <- .fixnex_write(c(
        "#NEXUS",
        "BEGIN CHARACTERS;",
        "DIMENSIONS NCHAR=4;",
        "FORMAT DATATYPE=DNA;",
        "MATRIX",
        "x ACGT",
        "y TTTT",
        ";",
        "END;"
    ))
    on.exit(unlink(f), add = TRUE)

    y <- nexus_read(f)
    expect_identical(names(y), c("x", "y"))
    expect_identical(as.character(y), c(x = "ACGT", y = "TTTT"))
})

test_that("single-token continuation rows still append to the current taxon", {
    f <- .fixnex_write(c(
        "#NEXUS",
        "BEGIN TAXA;",
        "DIMENSIONS NTAX=2;",
        "TAXLABELS a b;",
        "END;",
        "BEGIN CHARACTERS;",
        "DIMENSIONS NCHAR=8;",
        "FORMAT DATATYPE=DNA;",
        "MATRIX",
        "a ACGT",
        "  ACGT",
        "b TTTT",
        "  TTTT",
        ";",
        "END;"
    ))
    on.exit(unlink(f), add = TRUE)

    expect_identical(as.character(nexus_read(f)),
                     c(a = "ACGTACGT", b = "TTTTTTTT"))
})

test_that("fa_write: layout, positional type and legacy type agree", {
    x <- Biostrings::DNAStringSet(c(a = "ACGTACGT", b = "TTTTGGGG"))
    fs <- replicate(6L, tempfile(fileext = ".fas"))
    on.exit(unlink(fs), add = TRUE)

    fa_write(x, fs[1L], layout = "sequential")
    fa_write(x, fs[2L], "sequential")          # positional -> legacy type
    fa_write(x, fs[3L], type = "sequential")
    expect_identical(readLines(fs[1L]), readLines(fs[2L]))
    expect_identical(readLines(fs[1L]), readLines(fs[3L]))

    fa_write(x, fs[4L])                        # default: interleaved
    fa_write(x, fs[5L], layout = "interleaved")
    fa_write(x, fs[6L], type = "interleaved")
    expect_identical(readLines(fs[4L]), readLines(fs[5L]))
    expect_identical(readLines(fs[4L]), readLines(fs[6L]))

    expect_error(fa_write(x, tempfile(fileext = ".fas"),
                          type = "sequential", layout = "interleaved"),
                 "only one of 'type' or 'layout'")
})

test_that("phy_write: layout and legacy type agree (default sequential)", {
    x <- Biostrings::DNAStringSet(c(a = "ACGTACGT", b = "TTTTGGGG"))
    fs <- replicate(4L, tempfile(fileext = ".phy"))
    on.exit(unlink(fs), add = TRUE)

    phy_write(x, fs[1L], layout = "interleaved")
    phy_write(x, fs[2L], type = "interleaved")
    expect_identical(readLines(fs[1L]), readLines(fs[2L]))

    phy_write(x, fs[3L], layout = "sequential")
    phy_write(x, fs[4L], type = "sequential")
    expect_identical(readLines(fs[3L]), readLines(fs[4L]))

    phy_write(x, fs[1L])                       # default: sequential
    expect_identical(readLines(fs[1L]), readLines(fs[3L]))

    expect_error(phy_write(x, tempfile(fileext = ".phy"),
                           type = "sequential", layout = "interleaved"),
                 "only one of 'type' or 'layout'")
})

test_that("nexus_write rejects non-integer width, accepts integer width", {
    x <- Biostrings::DNAStringSet(c(a = "ACGT", b = "TTTT"))
    f <- tempfile(fileext = ".nex")
    on.exit(unlink(f), add = TRUE)

    expect_error(nexus_write(x, f, width = 2.5), "positive integer")
    expect_error(nexus_write(x, f, width = 2.5), "width")
    expect_error(nexus_write(x, f, width = Inf), "positive integer")

    nexus_write(x, f, layout = "interleaved", width = 2L)
    expect_identical(as.character(nexus_read(f)), as.character(x))
})
