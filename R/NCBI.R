##' Fetch sequences from NCBI by accession number
##'
##' `ncbi_fetch()` downloads one or more records from NCBI with \pkg{rentrez}
##' and returns a \pkg{Biostrings} XStringSet. Records are fetched one at a
##' time so that any network or parsing error can be attributed to a specific
##' accession; results are always returned in the same order as `acc`.
##'
##' @title Fetch NCBI sequences
##' @param acc a character vector of accession numbers. Surrounding whitespace
##'        is stripped; empty strings and `NA` are rejected. Unlike
##'        [ncbi_fa_read()], version suffixes (e.g. `.1`) are kept.
##' @param db NCBI database to query. Common choices are `"nuccore"` and
##'        `"protein"`; any other single non-empty database name is passed
##'        through to \pkg{rentrez}.
##' @param format one of `"fasta"` or `"genbank"`.
##' @param type sequence type passed to [fa_read()], one of `"auto"`, `"DNA"`,
##'        `"RNA"`, `"AA"`, `"Protein"` or `"unknown"`.
##' @return An XStringSet with one element per fetched record, in the order of
##'   `acc`. FASTA headers (or the GenBank SOURCE/ACCESSION header when
##'   `format = "genbank"`) are preserved as names.
##' @details NCBI request throttling and the optional API key are managed
##'   entirely by \pkg{rentrez} (e.g. `Sys.setenv(ENTREZ_KEY = "...")` or
##'   `rentrez::set_entrez_key()`); this package does not set or modify them.
##'   GenBank flat files are requested with `rettype = "gb"` (or `"gp"` for
##'   the `protein` database), the EFetch names for that format.
##' @export
##' @author Guangchuang Yu
##' @examples
##' \dontrun{
##' x <- ncbi_fetch("AB115403", format = "fasta")
##' y <- ncbi_fetch("AB115403", format = "genbank")
##' }
ncbi_fetch <- function(acc, db = "nuccore", format = c("fasta", "genbank"), type = "auto") {
    format <- match.arg(format, c("fasta", "genbank"))
    acc <- .ncbi_validate_acc(acc)
    db <- .ncbi_validate_db(db)
    type <- match.arg(type, c("DNA", "RNA", "AA", "Protein", "unknown", "auto"))

    rettype <- .ncbi_rettype(format, db)

    xsets <- lapply(acc, function(acc_i) {
        txt <- .ncbi_fetch_text(db, acc_i, rettype)
        fasta_txt <- if (identical(format, "fasta")) {
            .parse_ncbi_fasta_text(txt, acc_i)
        } else {
            .parse_ncbi_gb_text(txt, acc_i)
        }
        .ncbi_fasta_text_to_xset(fasta_txt, type, acc_i)
    })

    cls <- vapply(xsets, function(z) class(z)[1L], character(1L))
    if (length(unique(cls)) > 1L) {
        stop("sequences fetched for different accessions have inconsistent ",
             "types (", paste(unique(cls), collapse = ", "),
             "); set 'type' explicitly or fetch them separately",
             call. = FALSE)
    }
    do.call(c, xsets)
}

##' download genbank or fasta file by accession number
##'
##'
##' @title download_genbank
##' @param acc accession number(s)
##' @param db supported db, common choices are 'nuccore' and 'protein'
##' @param format one of 'genbank' or 'fasta'
##' @param outfile output file, by default, acc.gb or acc.fa
##' @return invisible vector of output file paths
##' @details Fetching is done via \pkg{rentrez}; its API key and rate limiting
##'   are used automatically. Each record is written atomically (a temporary
##'   file in the destination directory is renamed on success only).
##' @export
##' @author Guangchuang Yu
##' @examples
##' \dontrun{
##' tmpgb <- tempfile(fileext = '.gb')
##' tmpfa <- tempfile(fileext = '.fa')
##' download_genbank(acc='AB115403', format='genbank', outfile=tmpgb)
##' download_genbank(acc='AB115403', format='fasta', outfile=tmpfa)
##' }
download_genbank <- function(acc, db = "nuccore", format = "genbank", outfile = NULL) {
    if (!is.null(outfile) && (length(outfile) != length(acc))) {
        stop("'outfile' & 'acc' should be equal length...", call. = FALSE)
    }
    format <- match.arg(format, c("genbank", "fasta"))
    db <- .ncbi_validate_db(db)
    acc <- .ncbi_validate_acc(acc)

    ## keep the legacy behaviour of stripping version suffixes
    acc <- gsub("\\.\\d+", "", acc)

    ofs <- character(length(acc))
    for (i in seq_along(acc)) {
        of <- if (is.null(outfile)) NULL else outfile[i]
        ofs[i] <- download_genbank_item(acc[i], db, format, of)
    }
    invisible(ofs)
}

## internal: fetch one accession and write it to one file
download_genbank_item <- function(acc, db = "nuccore", format = "genbank", outfile = NULL) {
    format <- match.arg(format, c("genbank", "fasta"))
    db <- .ncbi_validate_db(db)
    acc <- .ncbi_validate_acc(acc)
    if (length(acc) != 1L) {
        stop("'acc' must be a single accession", call. = FALSE)
    }
    rettype <- .ncbi_rettype(format, db)

    if (is.null(outfile)) {
        suffix <- if (identical(format, "fasta")) ".fa" else ".gb"
        outfile <- paste0(acc, suffix)
    }

    txt <- .ncbi_fetch_text(db, acc, rettype)
    .ncbi_check_text(txt, acc)
    .ncbi_atomic_write(paste(txt, collapse = "\n"), outfile)
    invisible(outfile)
}

##' download fasta sequence by accession number and read as sequence object
##'
##' This is a thin compatibility wrapper around [ncbi_fetch()] with
##' `format = "fasta"`. For backwards compatibility, accession version
##' suffixes (e.g. `.1`) are stripped before fetching.
##'
##' @title ncbi_fa_read
##' @param acc accession number(s)
##' @param db supported db, common choices are 'nuccore' and 'protein'
##' @param type one of 'DNA', 'RNA', 'AA', 'Protein', 'unknown' or 'auto'
##' @return XStringSet object
##' @export
##' @author Guangchuang Yu
##' @examples
##' \dontrun{
##' x <- ncbi_fa_read(c('AB115403', 'AB115403.1'))
##' x
##' }
ncbi_fa_read <- function(acc, db = "nuccore", type = "auto") {
    acc <- .ncbi_validate_acc(acc)
    acc <- gsub("\\.\\d+", "", acc)
    ncbi_fetch(acc, db = db, format = "fasta", type = type)
}

## ---------------------------------------------------------------------------
## Internal helpers (all pure or file-local; no direct HTTP download code)
## ---------------------------------------------------------------------------

## validate and normalise an accession vector
.ncbi_validate_acc <- function(acc) {
    if (!is.character(acc)) acc <- as.character(acc)
    if (length(acc) == 0L) {
        stop("'acc' is empty", call. = FALSE)
    }
    if (anyNA(acc)) {
        stop("'acc' contains NA", call. = FALSE)
    }
    acc <- trimws(acc)
    if (any(!nzchar(acc))) {
        stop("'acc' contains an empty string", call. = FALSE)
    }
    acc
}

## validate a single NCBI database name
.ncbi_validate_db <- function(db) {
    if (!is.character(db) || length(db) != 1L || is.na(db) || !nzchar(trimws(db))) {
        stop("'db' must be a single non-empty character string", call. = FALSE)
    }
    trimws(db)
}

## EFetch rettype for a user-facing format: GenPept ("gp") for protein,
## GenBank ("gb") otherwise; FASTA needs no database-specific mapping.
.ncbi_rettype <- function(format, db) {
    switch(format,
           fasta = "fasta",
           genbank = if (identical(db, "protein")) "gp" else "gb")
}

## the only call into rentrez; kept as a seam so fetch errors can be tested
.ncbi_entrez_fetch <- function(db, id, rettype) {
    rentrez::entrez_fetch(db = db, id = id, rettype = rettype, retmode = "text")
}

## wrap fetch failures with the accession they belong to
.ncbi_fetch_text <- function(db, acc, rettype) {
    tryCatch(
        .ncbi_entrez_fetch(db, acc, rettype),
        error = function(e) {
            stop(sprintf("NCBI fetch failed for accession '%s' (db = '%s', rettype = '%s'): %s",
                         acc, db, rettype, conditionMessage(e)), call. = FALSE)
        }
    )
}

## reject empty replies and HTML error pages, naming the accession
.ncbi_check_text <- function(text, acc) {
    if (!length(text) || anyNA(text)) {
        stop(sprintf("NCBI returned empty content for accession '%s'", acc), call. = FALSE)
    }
    text <- paste(text, collapse = "\n")
    if (!nzchar(trimws(text))) {
        stop(sprintf("NCBI returned empty content for accession '%s'", acc), call. = FALSE)
    }
    first <- strsplit(text, "\n", fixed = TRUE)[[1L]][1L]
    if (grepl("^<(!DOCTYPE|html)", trimws(first), ignore.case = TRUE)) {
        stop(sprintf("NCBI returned an HTML error page for accession '%s'", acc), call. = FALSE)
    }
    invisible(TRUE)
}

## parse a FASTA reply: validate it and return the FASTA text unchanged
.parse_ncbi_fasta_text <- function(text, acc = "<accession>") {
    .ncbi_check_text(text, acc)
    text <- paste(text, collapse = "\n")
    if (!any(grepl("^>", strsplit(text, "\n", fixed = TRUE)[[1L]]))) {
        stop(sprintf("NCBI response for accession '%s' is not FASTA text", acc),
             call. = FALSE)
    }
    text
}

## parse a GenBank reply into a FASTA string, reusing the package parser
.parse_ncbi_gb_text <- function(text, acc = "<accession>") {
    .ncbi_check_text(text, acc)
    text <- paste(text, collapse = "\n")
    f <- tempfile(fileext = ".gb")
    on.exit(unlink(f), add = TRUE)
    cat(text, file = f)
    tryCatch(
        gb_read_item(f),
        error = function(e) {
            stop(sprintf("failed to parse GenBank record for accession '%s': %s",
                         acc, conditionMessage(e)), call. = FALSE)
        }
    )
}

## read combined FASTA text into the requested XStringSet class
.ncbi_fasta_text_to_xset <- function(fasta_text, type = "auto", acc = "<accession>") {
    f <- tempfile(fileext = ".fa")
    on.exit(unlink(f), add = TRUE)
    cat(fasta_text, file = f)
    tryCatch(
        fa_read(f, type = type),
        error = function(e) {
            stop(sprintf("failed to parse sequence for accession '%s': %s",
                         acc, conditionMessage(e)), call. = FALSE)
        }
    )
}

## write text to destfile atomically: temp file in the same directory first
.ncbi_atomic_write <- function(text, destfile) {
    dir <- dirname(destfile)
    if (!dir.exists(dir)) {
        dir.create(dir, recursive = TRUE, showWarnings = FALSE)
    }
    tmp <- tempfile(pattern = "seqmagick-ncbi-", tmpdir = dir)
    on.exit(unlink(tmp), add = TRUE)
    text <- paste(text, collapse = "\n")
    if (!grepl("\n$", text)) {
        text <- paste0(text, "\n")
    }
    cat(text, file = tmp)
    if (!file.rename(tmp, destfile)) {
        stop(sprintf("failed to move fetched content to '%s'", destfile), call. = FALSE)
    }
    invisible(destfile)
}
