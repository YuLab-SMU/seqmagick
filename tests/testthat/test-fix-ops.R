## Regression tests for the four audit findings fixed in this pass:
## lowercase consensus, protein consensus rejection, compressed renameTXT
## output, IUPAC-consistent fa_summary and silent pairwise hamming.

test_that("bs_consensus uppercases lowercase input before counting", {
    expect_equal(bs_consensus(Biostrings::BStringSet(c(a="acgt", b="acga"))),
                 "ACGW")
    expect_equal(bs_consensus(Biostrings::BStringSet(c(a="acgt", b="acgt"))),
                 "ACGT")
    expect_equal(bs_consensus(Biostrings::BStringSet(c(a="aaaa", b="aaat"))),
                 "AAAW")
})

test_that("bs_consensus keeps DNA/gap and r-threshold behaviour", {
    expect_equal(bs_consensus(Biostrings::BStringSet(c(a="A-", b="AT"))), "AT")
    expect_equal(bs_consensus(Biostrings::BStringSet(c(a="A--", b="A--"))), "A--")
    x <- Biostrings::BStringSet(c(a="AAAA", b="AAAA", c="AAAA", d="AAAT"))
    expect_equal(bs_consensus(x), "AAAW")
    expect_equal(bs_consensus(x, r=0.5), "AAAA")
})

test_that("consensus rejects protein input instead of returning all gaps", {
    expect_error(consensus(Biostrings::AAStringSet(c(p1="MKVL", p2="MKVL"))),
                 "only DNA")
    expect_error(bs_consensus(Biostrings::AAStringSet(c(p1="MKVL", p2="MKVL"))),
                 "only DNA")
    ## a BStringSet carrying protein-specific letters must not be silent
    expect_error(bs_consensus(Biostrings::BStringSet(c(p1="MKVF", p2="MKVF"))),
                 "only DNA")
    expect_error(consensus(Biostrings::BStringSet(c(p1="MKVF", p2="MKVF"))),
                 "only DNA")
    ## explicit non-DNA type still errors
    expect_error(bs_consensus(Biostrings::BStringSet(c(a="ACGT", b="ACGT")),
                              type="AA"),
                 "only DNA")
    ## ape AAbin must produce the same clear error, not a width() failure
    skip_if_not_installed("ape")
    aabin <- ape::as.AAbin(list(p1=c("M","K","V"), p2=c("M","K","V")))
    expect_error(consensus(aabin), "only DNA")
    expect_error(bs_consensus(aabin), "only DNA")

    ## valid DNA still works through the wrapper
    expect_equal(consensus(Biostrings::BStringSet(c(a="ACGT", b="ACGA"))),
                 "ACGW")
})

.read_gz <- function(p) {
    con <- gzfile(p, "r")
    on.exit(close(con))
    readLines(con, warn=FALSE)
}

test_that("renameTXT writes real gzip for .txt.gz input", {
    d <- file.path(tempdir(), "seqmagick.gz")
    dir.create(d, showWarnings=FALSE, recursive=TRUE)
    on.exit(unlink(d, recursive=TRUE), add=TRUE)
    txt <- file.path(d, "input.txt.gz")
    nms <- file.path(d, "names.txt.gz")

    con <- gzfile(txt, "w")
    writeLines(c(">00123_human", ">00456_mouse", ">00789_other"), con)
    close(con)
    con <- gzfile(nms, "w")
    writeLines(c("00123_HUMAN", "00456_MOUSE"), con)
    close(con)

    renameTXT(txt, nms)

    inf <- file.path(d, "input_IN.txt.gz")
    outf <- file.path(d, "input_OUT.txt.gz")
    expect_true(file.exists(inf))
    expect_true(file.exists(outf))
    expect_identical(as.integer(readBin(inf, "raw", 2)), c(31L, 139L))
    expect_identical(as.integer(readBin(outf, "raw", 2)), c(31L, 139L))
    expect_identical(.read_gz(inf), c("00123_HUMAN", "00456_MOUSE"))
    expect_identical(.read_gz(outf), ">00789_other")
})

test_that("renameTXT split=FALSE writes a gzip _rename file", {
    d <- file.path(tempdir(), "seqmagick.gz2")
    dir.create(d, showWarnings=FALSE, recursive=TRUE)
    on.exit(unlink(d, recursive=TRUE), add=TRUE)
    txt <- file.path(d, "input.txt.gz")
    nms <- file.path(d, "names.txt.gz")

    con <- gzfile(txt, "w"); writeLines(">00123_human", con); close(con)
    con <- gzfile(nms, "w"); writeLines("00123_NAME", con); close(con)

    renameTXT(txt, nms, split=FALSE)
    rf <- file.path(d, "input_rename.txt.gz")
    expect_true(file.exists(rf))
    expect_identical(as.integer(readBin(rf, "raw", 2)), c(31L, 139L))
    expect_identical(.read_gz(rf), "00123_NAME")
})

test_that("renameTXT supports bz2 and xz compressed output", {
    for (ext in c("bz2", "xz")) {
        d <- file.path(tempdir(), paste0("seqmagick.", ext))
        dir.create(d, showWarnings=FALSE, recursive=TRUE)
        on.exit(unlink(d, recursive=TRUE), add=TRUE)
        txt <- file.path(d, paste0("in.txt.", ext))
        nms <- file.path(d, paste0("nm.txt.", ext))
        op <- switch(ext, bz2=bzfile, xz=xzfile)

        con <- op(txt, "w"); writeLines(">00123_human", con); close(con)
        con <- op(nms, "w"); writeLines("00123_NAME", con); close(con)

        renameTXT(txt, nms, split=FALSE)
        rf <- file.path(d, paste0("in_rename.txt.", ext))
        magic <- as.integer(readBin(rf, "raw", 3))
        expect_identical(magic,
                         if (ext == "bz2") c(66L, 90L, 104L)
                         else c(253L, 55L, 122L))
        con <- op(rf, "r")
        expect_identical(readLines(con, warn=FALSE), "00123_NAME")
        close(con)
    }
})

test_that("fa_summary treats IUPAC codes as nucleic for BStringSet", {
    iupac <- "ACGTRYKMS"
    bs <- Biostrings::BStringSet(c(s1=iupac))
    ds <- Biostrings::DNAStringSet(c(s1=iupac))

    ## the two object paths agree: BStringSet is not misread as protein
    expect_identical(fa_summary(bs), fa_summary(ds))

    res <- fa_summary(bs)
    expect_false(is.na(res$GC_pct))
    expect_equal(res$GC_pct, 50)
    expect_equal(res$ambiguous_pct, round(100 * 5/9, 2))

    ## X is a nucleic placeholder in guess_sequence_type(), so a BStringSet
    ## carrying it must not be misread as protein either
    expect_false(is.na(fa_summary(Biostrings::BStringSet(c(s1="ACGTXN")))$GC_pct))
})

test_that("fa_summary keeps empty-input and protein GC=NA behaviour", {
    empty <- fa_summary(Biostrings::BStringSet())
    expect_equal(empty$n_seq, 0)
    expect_true(is.na(empty$GC_pct))

    prot <- Biostrings::AAStringSet(c(p1="MKV", p2="MKW"))
    expect_identical(fa_summary(prot)$GC_pct, NA_real_)
})

test_that("bs_hamming is silent for two sequences", {
    expect_silent(bs_hamming(Biostrings::BStringSet(c(a="ACGT", b="ACGA"))))
    ## count_indel semantics are unchanged
    expect_equal(bs_hamming(Biostrings::BStringSet(c(a="AC-GT", b="ACAGT")),
                            count_indel=TRUE), 1)
    expect_silent(bs_hamming(Biostrings::BStringSet(c(a="AC-GT", b="ACAGT"))))
})
