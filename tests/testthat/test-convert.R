test_that("as.dnabin converts DNAStringSet and round-trips through as_xstringset", {
    skip_if_not_installed("ape")

    dna <- Biostrings::DNAStringSet(c(
        s1 = "acgtNRY--",
        s2 = "TTTTNNNN",
        s3 = "A-G-C-T-N"
    ))

    db <- as.dnabin(dna)

    expect_s3_class(db, "DNAbin")
    expect_identical(names(db), names(dna))
    expect_identical(
        toupper(vapply(as.character(db), paste0, character(1L), collapse = "")),
        as.character(dna)
    )

    rt <- as_xstringset(db)
    expect_s4_class(rt, "DNAStringSet")
    expect_identical(as.character(rt), as.character(dna))
    expect_identical(names(rt), names(dna))
})

test_that("as.aabin converts AAStringSet and round-trips through as_xstringset", {
    skip_if_not_installed("ape")

    aa <- Biostrings::AAStringSet(c(
        p1 = "MAE-GKLX",
        p2 = "MWKFTEST"
    ))

    ab <- as.aabin(aa)

    expect_s3_class(ab, "AAbin")
    expect_identical(names(ab), names(aa))
    expect_identical(
        vapply(as.character(ab), paste0, character(1L), collapse = ""),
        as.character(aa)
    )

    rt <- as_xstringset(ab)
    expect_s4_class(rt, "AAStringSet")
    expect_identical(as.character(rt), as.character(aa))
    expect_identical(names(rt), names(aa))
})

test_that("nucleotide/protein type mismatches raise clear errors", {
    skip_if_not_installed("ape")

    aa <- Biostrings::AAStringSet(c(p1 = "MAE-GKLX"))
    dna <- Biostrings::DNAStringSet(c(s1 = "ACGTNRY"))
    rna <- Biostrings::RNAStringSet(c(r1 = "ACGUNRY"))

    expect_error(as.dnabin(aa), "protein, not nucleotide")
    expect_error(as.dnabin(as.aabin(aa)), "protein, not nucleotide")

    expect_error(as.aabin(dna), "nucleic acid")
    expect_error(as.aabin(rna), "nucleic acid")
    expect_error(as.aabin(as.dnabin(dna)), "nucleic acid")
})

test_that("RNAStringSet is converted to DNAbin with U->T and a warning", {
    skip_if_not_installed("ape")

    rna <- Biostrings::RNAStringSet(c(r1 = "ACGUUNRY", r2 = "UUUU"))
    expect_warning(db <- as.dnabin(rna), "U was converted to T")

    expect_s3_class(db, "DNAbin")
    expect_identical(names(db), names(rna))
    expect_identical(
        toupper(vapply(as.character(db), paste0, character(1L), collapse = "")),
        c(r1 = "ACGTTNRY", r2 = "TTTT")
    )
})

test_that("as_xstringset accepts character vectors, matrices and lists", {
    skip_if_not_installed("ape")

    ## character vector: auto detection from the first sequence
    chr <- c(a = "ACGTACGTACGTNRY", b = "TTTTTTTTTTTTTTTTNNNN-")
    rt <- as_xstringset(chr)
    expect_s4_class(rt, "DNAStringSet")
    expect_identical(as.character(rt), chr)
    expect_identical(names(rt), names(chr))

    ## character matrix (one sequence per row)
    mat <- matrix(c("A", "C", "G", "T", "T", "T", "N", "N"),
                  nrow = 2L, byrow = TRUE,
                  dimnames = list(c("m1", "m2"), NULL))
    rt2 <- as_xstringset(mat)
    expect_s4_class(rt2, "DNAStringSet")
    expect_identical(as.character(rt2), c(m1 = "ACGT", m2 = "TTNN"))
    expect_identical(names(rt2), c("m1", "m2"))

    ## list of character vectors
    lst <- list(l1 = c("A", "C", "G"), l2 = c("T", "T", "T"))
    rt3 <- as_xstringset(lst)
    expect_s4_class(rt3, "DNAStringSet")
    expect_identical(as.character(rt3), c(l1 = "ACG", l2 = "TTT"))
})

test_that("as_xstringset handles both list and matrix ape DNAbin forms", {
    skip_if_not_installed("ape")

    ## list form (produced by as.dnabin)
    dna <- Biostrings::DNAStringSet(c(s1 = "ACGTNRY", s2 = "TTT---"))
    db_list <- as.dnabin(dna)
    expect_identical(as.character(as_xstringset(db_list)), as.character(dna))

    ## matrix form (built directly with ape)
    mat <- matrix(c("a", "c", "g", "t", "n", "r", "y", "-"),
                  nrow = 2L, byrow = TRUE)
    dimnames(mat) <- list(c("x", "y"), NULL)
    db_mat <- ape::as.DNAbin(mat)
    expect_identical(class(db_mat), "DNAbin")

    rt <- as_xstringset(db_mat)
    expect_s4_class(rt, "DNAStringSet")
    expect_identical(as.character(rt), c(x = "ACGT", y = "NRY-"))
    expect_identical(names(rt), c("x", "y"))

    ## vector form (a single sequence stored as a raw vector)
    db_vec <- ape::as.DNAbin(strsplit("ACGTNRY-", "")[[1L]])
    expect_identical(as.character(as_xstringset(db_vec)), "ACGTNRY-")
})

test_that("as_xstringset respects explicit type and validates it", {
    skip_if_not_installed("ape")

    db <- as.dnabin(Biostrings::DNAStringSet(c(s1 = "ACGT")))

    ## RNA mapping: T -> U
    rna <- as_xstringset(db, type = "RNA")
    expect_s4_class(rna, "RNAStringSet")
    expect_identical(as.character(rna), c(s1 = "ACGU"))

    ## alias handling and case-insensitivity
    expect_s4_class(as_xstringset("ACDEFG", type = "protein"), "AAStringSet")
    expect_s4_class(as_xstringset("ACGT", type = "dna"), "DNAStringSet")
    expect_s4_class(as_xstringset("ACGT", type = "unknown"), "BStringSet")

    ## ? -> X mapping for AAStringSet (with a warning)
    ab <- as.aabin(c(p = "MA?E"))
    expect_warning(rt <- as_xstringset(ab), "mapped '?' to 'X'", fixed = TRUE)
    expect_identical(as.character(rt), c(p = "MAXE"))

    ## invalid type
    expect_error(as_xstringset("ACGT", type = "nonsense"), "unsupported type")
})

test_that("XStringSet input is returned unchanged and empty inputs are stable", {
    skip_if_not_installed("ape")

    dna <- Biostrings::DNAStringSet(c(s1 = "ACGT"))
    expect_identical(as_xstringset(dna), dna)

    ## empty DNA input
    empty_dna <- Biostrings::DNAStringSet()
    db <- as.dnabin(empty_dna)
    expect_s3_class(db, "DNAbin")
    expect_length(db, 0L)
    expect_s4_class(as_xstringset(db), "DNAStringSet")
    expect_length(as_xstringset(db), 0L)

    ## empty AA input
    empty_aa <- Biostrings::AAStringSet()
    ab <- as.aabin(empty_aa)
    expect_s3_class(ab, "AAbin")
    expect_length(ab, 0L)
    expect_s4_class(as_xstringset(ab), "AAStringSet")
    expect_length(as_xstringset(ab), 0L)

    ## empty character input defaults to an empty DNAStringSet
    expect_s4_class(as_xstringset(character(0)), "DNAStringSet")
    expect_length(as_xstringset(character(0)), 0L)
})

test_that("as.dnabin/as.aabin accept already-converted bin objects unchanged", {
    skip_if_not_installed("ape")

    db <- as.dnabin(Biostrings::DNAStringSet("ACGT"))
    expect_identical(as.dnabin(db), db)

    ab <- as.aabin(Biostrings::AAStringSet("MAEK"))
    expect_identical(as.aabin(ab), ab)
})
