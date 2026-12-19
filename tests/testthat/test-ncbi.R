## Offline tests for the rentrez-based NCBI helpers.
## No network calls are made: the single rentrez seam (.ncbi_entrez_fetch) is
## mocked with local FASTA / GenBank text via testthat::local_mocked_bindings.

.ncbi_fasta_txt <- function(...) paste(c(...), collapse = "\n")

.ncbi_gb_txt <- function(acc = "AB115403", source = "Homo sapiens", seq = "ACGTACGT") {
    paste(c(
        sprintf("LOCUS       %s                   %d bp    DNA     linear   PLN 01-JAN-2020",
                acc, nchar(seq)),
        sprintf("SOURCE      %s", source),
        sprintf("  ORGANISM  %s", source),
        sprintf("ACCESSION   %s", acc),
        "FEATURES             Location/Qualifiers",
        "ORIGIN",
        sprintf("        1 %s", seq),
        "//"
    ), collapse = "\n")
}

test_that("ncbi_fetch validates acc, db, format and type before fetching", {
    expect_error(ncbi_fetch(character(0)), "'acc' is empty")
    expect_error(ncbi_fetch(c("A", NA_character_)), "'acc' contains NA")
    expect_error(ncbi_fetch(""), "'acc' contains an empty string")
    expect_error(ncbi_fetch("   "), "'acc' contains an empty string")
    expect_error(ncbi_fetch("A", format = "txt"), "should be one of")
    expect_error(ncbi_fetch("A", db = ""), "'db'")
    expect_error(ncbi_fetch("A", db = NA_character_), "'db'")
    expect_error(ncbi_fetch("A", db = c("nuccore", "protein")), "'db'")
    expect_error(ncbi_fetch("A", type = "bogus"), "should be one of")
})

test_that("download_genbank validates outfile length and parameters before fetching", {
    expect_error(download_genbank(c("A", "B"), outfile = "one.fa"), "equal length")
    expect_error(download_genbank("A", format = "txt"), "should be one of")
    expect_error(download_genbank("A", db = ""), "'db'")
})

test_that(".ncbi_rettype maps genbank to the EFetch name for each database", {
    expect_identical(.ncbi_rettype("fasta", "nuccore"), "fasta")
    expect_identical(.ncbi_rettype("genbank", "nuccore"), "gb")
    expect_identical(.ncbi_rettype("genbank", "protein"), "gp")
})

test_that(".parse_ncbi_fasta_text keeps multi-record FASTA text and rejects bad input", {
    txt <- .ncbi_fasta_txt(">a description", "ACGT", ">b", "TTTT")
    expect_identical(.parse_ncbi_fasta_text(txt, "A"), txt)
    expect_error(.parse_ncbi_fasta_text("", "A"), "empty content.*A")
    expect_error(.parse_ncbi_fasta_text("<!DOCTYPE html><html>bad</html>", "A"),
                 "HTML error page.*A")
    expect_error(.parse_ncbi_fasta_text("<html>bad</html>", "A"),
                 "HTML error page.*A")
    expect_error(.parse_ncbi_fasta_text("not a fasta reply", "ACCFA"), "ACCFA.*not FASTA")
})

test_that(".parse_ncbi_gb_text converts a GenBank record to FASTA", {
    txt <- .ncbi_gb_txt("AB115403", "Homo sapiens", "ACGTACGT")
    fasta <- .parse_ncbi_gb_text(txt, "AB115403")
    expect_true(grepl("^>Homo sapiens\\(AB115403\\)", fasta))
    expect_true(grepl("ACGTACGT", fasta, fixed = TRUE))
    expect_error(.parse_ncbi_gb_text("<!DOCTYPE html>", "X"), "HTML error page.*X")
})

test_that(".ncbi_fasta_text_to_xset reads sequences, names and explicit type", {
    txt <- .ncbi_fasta_txt(">a", "ACGT", ">b", "TTTT")
    x <- .ncbi_fasta_text_to_xset(txt, "DNA", "A")
    expect_s4_class(x, "DNAStringSet")
    expect_identical(unname(as.character(x)), c("ACGT", "TTTT"))
    expect_identical(names(x), c("a", "b"))
    expect_error(.ncbi_fasta_text_to_xset("not fasta", "auto", "BAD"), "BAD")
})

test_that(".ncbi_fetch_text wraps fetch errors with the accession", {
    local_mocked_bindings(
        .ncbi_entrez_fetch = function(db, id, rettype) stop("boom")
    )
    expect_error(.ncbi_fetch_text("nuccore", "ACC123", "fasta"), "ACC123.*boom")
})

test_that("ncbi_fetch fetches per accession and preserves input order", {
    txt1 <- .ncbi_fasta_txt(">gi|1 first", "ACGT")
    txt2 <- .ncbi_fasta_txt(">gi|2 second", "TTTT")
    local_mocked_bindings(
        .ncbi_entrez_fetch = function(db, id, rettype) {
            if (identical(id, "A")) txt1 else txt2
        }
    )
    x <- ncbi_fetch(c("A", "B"))
    expect_s4_class(x, "DNAStringSet")
    expect_length(x, 2L)
    expect_identical(unname(as.character(x)), c("ACGT", "TTTT"))
    expect_identical(names(x), c("gi|1 first", "gi|2 second"))
})

test_that("ncbi_fetch handles genbank format via the mocked fetch", {
    txt <- .ncbi_gb_txt("AB115403", "Homo sapiens", "ACGTACGT")
    local_mocked_bindings(
        .ncbi_entrez_fetch = function(db, id, rettype) {
            expect_identical(rettype, "gb")
            txt
        }
    )
    x <- ncbi_fetch("AB115403", format = "genbank")
    expect_s4_class(x, "DNAStringSet")
    expect_identical(unname(as.character(x)), "ACGTACGT")
    expect_identical(names(x), "Homo sapiens(AB115403)")
})

test_that("ncbi_fetch keeps version suffixes while ncbi_fa_read strips them", {
    txt <- .ncbi_fasta_txt(">gi|1", "ACGT")
    seen <- character()
    local_mocked_bindings(
        .ncbi_entrez_fetch = function(db, id, rettype) {
            seen <<- c(seen, id)
            txt
        }
    )
    x1 <- ncbi_fetch("AB115403.1")
    expect_identical(seen, "AB115403.1")
    x2 <- ncbi_fa_read("AB115403.1")
    expect_identical(seen, c("AB115403.1", "AB115403"))
    expect_identical(unname(as.character(x1)), "ACGT")
    expect_identical(unname(as.character(x2)), "ACGT")
})

test_that("ncbi_fetch surfaces empty / HTML / fetch errors with the accession", {
    local_mocked_bindings(.ncbi_entrez_fetch = function(db, id, rettype) "")
    expect_error(ncbi_fetch("ACCEMPTY"), "empty content.*ACCEMPTY")

    local_mocked_bindings(.ncbi_entrez_fetch = function(db, id, rettype) "<html>oops</html>")
    expect_error(ncbi_fetch("ACCHTML"), "HTML error page.*ACCHTML")

    local_mocked_bindings(.ncbi_entrez_fetch = function(db, id, rettype) stop("boom"))
    expect_error(ncbi_fetch("ACCFAIL"), "ACCFAIL.*boom")
})

test_that("download_genbank writes each accession to one atomic file", {
    txt <- .ncbi_fasta_txt(">a", "ACGT")
    local_mocked_bindings(
        .ncbi_entrez_fetch = function(db, id, rettype) txt
    )
    d <- tempdir()
    f1 <- file.path(d, "seqmagick-o1.fa")
    f2 <- file.path(d, "seqmagick-o2.fa")
    on.exit(unlink(c(f1, f2)), add = TRUE)

    ofs <- download_genbank(c("A", "B"), format = "fasta", outfile = c(f1, f2))
    expect_identical(ofs, c(f1, f2))
    expect_true(all(file.exists(c(f1, f2))))
    expect_identical(readLines(f1, warn = FALSE), c(">a", "ACGT"))
    expect_identical(readLines(f2, warn = FALSE), c(">a", "ACGT"))
})

test_that("download_genbank reports fetch failures without leaving a target file", {
    local_mocked_bindings(.ncbi_entrez_fetch = function(db, id, rettype) stop("boom"))
    f <- file.path(tempdir(), "seqmagick-never-written.gb")
    on.exit(unlink(f), add = TRUE)
    expect_error(download_genbank("ACCFAIL", outfile = f), "ACCFAIL.*boom")
    expect_false(file.exists(f))
})
