## Regression tests for sequence operations: consensus, hamming, lengths,
## summaries, filtering, id/rename helpers and replaceInside. Offline only.

test_that("bs_consensus produces IUPAC consensus and handles gaps", {
    expect_equal(bs_consensus(Biostrings::BStringSet(c(a = "AAAA", b = "AAAT"))), "AAAW")
    expect_equal(bs_consensus(Biostrings::BStringSet(c(a = "A-", b = "AT"))), "AT")
    expect_equal(bs_consensus(Biostrings::BStringSet(c(a = "AAAA", b = "AAAA"))), "AAAA")
    expect_equal(substr(bs_consensus(Biostrings::BStringSet(c(a = "A--", b = "A--"))), 2, 3), "--")
})

test_that("bs_consensus rejects unaligned input and agrees with consensus()", {
    expect_error(bs_consensus(Biostrings::BStringSet(c(a = "AAAA", b = "AAA"))))

    x <- Biostrings::BStringSet(c(a = "AAAA", b = "AAAT"))
    expect_equal(consensus(x), bs_consensus(x))

    g <- Biostrings::BStringSet(c(a = "A-", b = "AT"))
    expect_equal(consensus(g), bs_consensus(g))
})

test_that("bs_consensus r threshold: IUPAC at r=1, majority at r=0.5", {
    x <- Biostrings::BStringSet(c(a = "AAAA", b = "AAAA", c = "AAAA", d = "AAAT"))
    expect_equal(bs_consensus(x), "AAAW")
    expect_equal(bs_consensus(x, r = 0.5), "AAAA")

    expect_equal(bs_consensus(Biostrings::BStringSet(c(a = "AA", b = "AC"))), "AM")
    expect_equal(bs_consensus(Biostrings::BStringSet(c(a = "AA", b = "AG"))), "AR")
    expect_equal(bs_consensus(Biostrings::BStringSet(c(a = "CC", b = "CT"))), "CY")
})

test_that("bs_hamming returns a scalar for two sequences and a matrix for many", {
    two <- Biostrings::BStringSet(c(a = "ACGT", b = "ACGA"))
    expect_equal(suppressMessages(bs_hamming(two)), 1)

    three <- Biostrings::BStringSet(c(a = "ACGT", b = "ACGA", c = "TTTT"))
    m <- suppressMessages(bs_hamming(three))
    expect_true(is.matrix(m))
    expect_identical(dim(m), c(3L, 3L))
    expect_equal(unname(diag(m)), c(0, 0, 0))
    expect_equal(m["a", "b"], 1)
    expect_equal(m, t(m))
})

test_that("bs_hamming validates lengths and honours count_indel", {
    bad <- Biostrings::BStringSet(c(a = "ACGT", b = "ACG"))
    expect_error(bs_hamming(bad))

    x <- Biostrings::BStringSet(c(a = "AC-GT", b = "ACAGT"))
    expect_equal(suppressMessages(bs_hamming(x, count_indel = FALSE)), 0)
    expect_equal(bs_hamming(x, count_indel = TRUE), 1)
})

test_that("seqlen returns named lengths with gaps removed", {
    f <- tempfile(fileext = ".fa")
    on.exit(unlink(f), add = TRUE)
    writeLines(c(">s1", "AC-GT", ">s2", "AAAA"), f)
    expect_equal(seqlen(f), c(s1 = 4, s2 = 4))
})

test_that("fa_summary keeps the DNA GC and ambiguity statistics", {
    f <- tempfile(fileext = ".fa")
    on.exit(unlink(f), add = TRUE)
    writeLines(c(">s1", "ACGT", ">s2", "ACGN", ">s3", "GT--"), f)

    res <- fa_summary(f)
    expect_equal(res$n_seq, 3)
    expect_equal(res$GC_pct, round(100 * 5 / 9, 2))
    expect_equal(res$ambiguous_pct, 25)
})

test_that("fa_summary returns NA GC for protein and stays quiet on empty fasta", {
    prot <- Biostrings::AAStringSet(c(p1 = "MKV", p2 = "MKW"))
    expect_identical(fa_summary(prot)$GC_pct, NA_real_)

    expect_warning(empty <- fa_summary(Biostrings::BStringSet()), NA)
    expect_equal(empty$n_seq, 0)
    expect_false(any(is.infinite(as.numeric(empty$GC_pct))))
})

test_that("bs_filter filters by description and by sequence", {
    x <- Biostrings::BStringSet(c(s1 = "AAAA", s2 = "CCCC"))
    expect_identical(names(bs_filter(x, "s1", by = "description")), "s1")
    expect_identical(names(bs_filter(x, "AA", by = "sequence")), "s1")
})

test_that("bs_filter returns an empty XStringSet with a message on no match", {
    x <- Biostrings::BStringSet(c(s1 = "AAAA", s2 = "CCCC"))
    res <- expect_message(bs_filter(x, "ZZZ", by = "description"), "pattern not found")
    expect_s4_class(res, "XStringSet")
    expect_length(res, 0L)
})

test_that("bs_filter errors clearly when descriptions are missing", {
    x <- Biostrings::BStringSet(c("AAAA", "CCCC"))
    expect_error(bs_filter(x, "AAAA", by = "description"))
})

test_that("get_id splits repeated separators, handles out-of-range and names", {
    expect_equal(get_id("sp1   desc", sep = " ", position = 2), "desc")
    expect_true(is.na(get_id("sp1 desc", sep = " ", position = 5)))
    expect_equal(get_id(c(a = "sp1 desc"), sep = " ", position = 1), c(a = "sp1"))
})

test_that("bs_rename replaces a token selected by sep and position", {
    x <- Biostrings::BStringSet(c("s1.v2" = "AAAA", "s2.v2" = "CCCC", "s3.v2" = "GGGG"))
    m <- data.frame(V1 = c("s1", "s2"), V2 = c("human", "mouse"))

    z <- bs_rename(x, m, sep = ".", position = 2)
    expect_identical(names(z), c("s1.human", "s2.mouse", "s3.v2"))
})

test_that("bs_rename tolerates duplicate mapping keys and unmatched names", {
    x <- Biostrings::BStringSet(c(a = "AAAA", b = "CCCC", c = "GGGG"))
    m <- data.frame(V1 = c("a", "a"), V2 = c("first", "second"))

    z <- expect_message(bs_rename(x, m), "failed to rename")
    expect_identical(names(z), c("first", "b", "c"))
})

test_that("fa_rename matches leading-zero IDs from the mapping file", {
    f <- tempfile(fileext = ".fa")
    m <- tempfile()
    on.exit(unlink(c(f, m)), add = TRUE)

    writeLines(c(">00123", "ACGT"), f)
    write.table(data.frame(V1 = "00123", V2 = "new"), m, sep = "\t",
                quote = FALSE, row.names = FALSE, col.names = FALSE)

    y <- fa_rename(f, m)
    expect_identical(names(y), "new")
})

test_that("renameTXT adds suffixes only to the basename and handles duplicates", {
    d <- file.path(tempdir(), "seqmagick.a.b")
    dir.create(d, showWarnings = FALSE, recursive = TRUE)
    on.exit(unlink(d, recursive = TRUE), add = TRUE)
    txt <- file.path(d, "input.txt")
    nms <- file.path(d, "names.txt")

    writeLines(c(">00123_human_old", ">00456_mouse_old", ">00789_other_old"), txt)
    writeLines(c("00123_HUMAN", "00456_MOUSE", "00456_DUP"), nms)

    expect_warning(renameTXT(txt, nms), "multiple match")

    inf <- file.path(d, "input_IN.txt")
    outf <- file.path(d, "input_OUT.txt")
    expect_true(file.exists(inf))
    expect_true(file.exists(outf))
    expect_identical(readLines(inf), c("00123_HUMAN", "00456_MOUSE"))
    expect_identical(readLines(outf), ">00789_other_old")
    expect_false(file.exists(gsub("\\.", "_IN\\.", txt)))
})

test_that("renameTXT split=FALSE writes a single _rename file", {
    d <- file.path(tempdir(), "seqmagick.ren.dir")
    dir.create(d, showWarnings = FALSE, recursive = TRUE)
    on.exit(unlink(d, recursive = TRUE), add = TRUE)
    txt <- file.path(d, "input.txt")
    nms <- file.path(d, "names.txt")

    writeLines(">00123_desc", txt)
    writeLines("00123_NAME", nms)
    renameTXT(txt, nms, split = FALSE)
    expect_true(file.exists(file.path(d, "input_rename.txt")))
})

test_that("replaceInside.character keeps terminal gaps and fills internal gaps", {
    expect_identical(
        seqmagick:::replaceInside.character("----ABC--ABDC---EDFFF---"),
        "----ABCNNABDCNNNEDFFF---"
    )
})

test_that("replaceInside.character stays fast with long terminal-gap runs", {
    s <- paste0(strrep("-", 5000), "ACGT", strrep("-", 5000))
    elapsed <- system.time(res <- seqmagick:::replaceInside.character(s))[["elapsed"]]
    expect_identical(res, s)
    expect_lt(elapsed, 10)
})

test_that("replaceInside preserves the protein alphabet and never overwrites input", {
    f <- tempfile(fileext = ".fa")
    outf <- tempfile(fileext = ".fa")
    on.exit(unlink(c(f, outf)), add = TRUE)

    writeLines(c(">p1", "MKV--L"), f)
    before <- readLines(f)
    res <- replaceInside(f, outfile = outf)

    expect_s4_class(res, "XStringSet")
    expect_identical(unname(as.character(res)), "MKVNNL")
    expect_identical(readLines(f), before)
    expect_identical(unname(as.character(fa_read(outf))), "MKVNNL")
})

test_that("replaceInside handles bz2-compressed fasta", {
    f <- tempfile(fileext = ".fa.bz2")
    outf <- tempfile(fileext = ".fa")
    on.exit(unlink(c(f, outf)), add = TRUE)

    con <- bzfile(f, "wb")
    writeLines(c(">s1", "AC--GT"), con)
    close(con)

    res <- replaceInside(f, outfile = outf)
    expect_identical(unname(as.character(res)), "ACNNGT")
    expect_identical(unname(as.character(fa_read(outf))), "ACNNGT")
})
