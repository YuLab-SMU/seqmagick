##' Read a NEXUS sequence alignment block
##'
##' Reads the sequence matrix of a NEXUS file (`CHARACTERS` or `DATA` block).
##' Tree blocks (`TREES`) are ignored -- NEXUS tree files should be read with
##' `treeio::read.nexus()` instead.
##'
##' Both `NOLABELS` matrices (names come from the `TAXA` block's `TAXLABELS`)
##' and labelled matrices are supported, as are interleaved matrices, sequence
##' lines wrapped over several lines, quoted taxon names (single or double
##' quotes, with `''` escaping) and `[ ... ]` comments (including multi-line
##' comments; quoted text is never treated as a comment).
##'
##' If `MATCHCHAR` is declared (commonly `.`), every match character after the
##' first sequence is restored from the first sequence at the same position.
##' A `MISSING` character (commonly `?`) is replaced by `N` for DNA/RNA and by
##' `X` for protein sequences when it is not a legal character of that
##' alphabet; a custom `GAP` character is normalised to `-`. With
##' `type = "auto"` the `DATATYPE` of the `FORMAT` command decides the result
##' class (`DNA`/`NUCLEOTIDE` -> `DNAStringSet`, `RNA` -> `RNAStringSet`,
##' `PROTEIN` -> `AAStringSet`, `STANDARD` -> `BStringSet`); when `DATATYPE`
##' is absent the type is guessed from the sequences.
##'
##' @param file NEXUS file; gzip/bzip2/xz compressed files are supported.
##' @param type one of 'DNA', 'RNA', 'AA', 'Protein', 'unknown' or 'auto'.
##' @return an `XStringSet` object, named and ordered as `TAXLABELS`.
##' @export
##' @author Guangchuang Yu
##' @examples
##' f <- tempfile(fileext = ".nex")
##' writeLines(c(
##'     "#NEXUS",
##'     "BEGIN DATA;",
##'     "DIMENSIONS NCHAR=8 NTAX=2;",
##'     "FORMAT DATATYPE=DNA;",
##'     "MATRIX",
##'     "alpha ACGTACGT",
##'     "beta  TTTTGGGG",
##'     ";",
##'     "END;"
##' ), f)
##' nexus_read(f)
##' unlink(f)
nexus_read <- function(file, type = "auto") {
    type <- match.arg(type, c("DNA", "RNA", "AA", "Protein", "unknown", "auto"))

    txt <- .nx_strip_comments(.read_lines_any(file))
    ## the #NEXUS header is not a semicolon-terminated command
    txt <- sub("^[ \t]*#NEXUS[^\n]*\n", "", txt, ignore.case = TRUE)
    stmts <- .nx_statements(txt)
    blocks <- .nx_blocks(stmts)
    if (!length(blocks)) {
        stop("not a NEXUS file (no BEGIN block found): '",
             basename(file), "'", call. = FALSE)
    }

    ## ---- TAXA / TAXLABELS -------------------------------------------------
    taxlabels <- character()
    ntax <- NA_integer_
    if ("TAXA" %in% names(blocks)) {
        tb <- blocks[["TAXA"]]
        ntax <- .nx_dim(tb, "NTAX")
        ls <- tb[grepl("^TAXLABELS\\b", tb, ignore.case = TRUE, perl = TRUE)]
        for (s in ls) {
            lab <- .nx_tokenize(sub("^TAXLABELS\\b", "", s,
                                    ignore.case = TRUE, perl = TRUE))
            taxlabels <- c(taxlabels, lab)
        }
    }

    ## ---- sequence blocks --------------------------------------------------
    seq_blocks <- blocks[names(blocks) %in% c("CHARACTERS", "DATA")]
    if (!length(seq_blocks)) {
        if ("TREES" %in% names(blocks)) {
            stop("NEXUS file '", basename(file), "' contains a TREES block but ",
                 "no sequence matrix; use treeio::read.nexus() for tree files",
                 call. = FALSE)
        }
        stop("no CHARACTERS/DATA sequence block found in NEXUS file '",
             basename(file), "'", call. = FALSE)
    }

    sbstmts <- unlist(seq_blocks, use.names = FALSE)
    nchar_dim <- .nx_dim(sbstmts, "NCHAR")
    ntax_dim <- .nx_dim(sbstmts, "NTAX")
    if (is.na(ntax_dim)) ntax_dim <- ntax
    fmt <- .nx_format(sbstmts)
    rows <- .nx_matrix_rows(sbstmts)
    if (!length(rows)) {
        stop("no MATRIX command found in the NEXUS sequence block of '",
             basename(file), "'", call. = FALSE)
    }

    if (fmt$nolabels && !length(taxlabels)) {
        n <- if (!is.na(ntax_dim)) ntax_dim else length(rows[[1L]])
        taxlabels <- paste0("seq", seq_len(n))
    }
    nseq_expected <- if (!is.na(ntax_dim)) {
        ntax_dim
    } else if (length(taxlabels)) {
        length(taxlabels)
    } else {
        length(rows[[1L]])
    }

    seqs <- .nx_assemble(taxlabels, rows, fmt$nolabels, nseq_expected,
                         file = basename(file))

    ## ---- validate before any character substitution ----------------------
    lens <- nchar(seqs)
    if (!is.na(nchar_dim) && any(lens != nchar_dim)) {
        stop("NEXUS sequence length mismatch in '", basename(file), "': expected ",
             nchar_dim, ", found ", paste(sort(unique(lens)), collapse = ", "),
             call. = FALSE)
    }
    if (!is.na(ntax_dim) && length(seqs) != ntax_dim) {
        stop("NEXUS taxa count mismatch in '", basename(file), "': expected ",
             ntax_dim, ", found ", length(seqs), call. = FALSE)
    }

    ## ---- resolve the output type -----------------------------------------
    typ <- NA_character_
    if (!identical(type, "auto")) {
        typ <- type
    } else if (!is.na(fmt$datatype)) {
        typ <- switch(fmt$datatype,
                      DNA = "DNA", NUCLEOTIDE = "DNA", RNA = "RNA",
                      PROTEIN = "AA", STANDARD = "UNKNOWN", NA_character_)
        if (is.null(typ)) typ <- NA_character_
    }
    if (is.na(typ)) {
        guess_input <- seqs[1L]
        if (!is.na(fmt$missing) && nzchar(fmt$missing)) {
            guess_input <- gsub(fmt$missing, "N", guess_input, fixed = TRUE)
        }
        typ <- guess_sequence_type(guess_input)
    }

    ## ---- MATCHCHAR: restore from the first sequence ----------------------
    if (!is.na(fmt$matchchar) && nzchar(fmt$matchchar) && length(seqs) > 1L) {
        ref <- strsplit(seqs[1L], "", fixed = TRUE)[[1L]]
        for (i in seq.int(2L, length(seqs))) {
            cur <- strsplit(seqs[i], "", fixed = TRUE)[[1L]]
            hit <- which(cur == fmt$matchchar)
            if (length(hit)) {
                if (max(hit) > length(ref)) {
                    stop("MATCHCHAR position outside the first sequence in '",
                         basename(file), "'", call. = FALSE)
                }
                cur[hit] <- ref[hit]
                seqs[i] <- paste0(cur, collapse = "")
            }
        }
    }

    ## ---- MISSING / GAP normalisation -------------------------------------
    utyp <- toupper(typ)
    if (!is.na(fmt$missing) && nzchar(fmt$missing) &&
        utyp %in% c("DNA", "RNA", "AA", "PROTEIN")) {
        valid <- if (utyp == "DNA") {
            strsplit("ACGTNRYSWKMBDHV-", "")[[1L]]
        } else if (utyp == "RNA") {
            strsplit("ACGUNRYSWKMBDHV-", "")[[1L]]
        } else {
            c(LETTERS, "-", "*")
        }
        if (!(toupper(fmt$missing) %in% toupper(valid))) {
            repl <- if (utyp %in% c("DNA", "RNA")) "N" else "X"
            seqs <- gsub(fmt$missing, repl, seqs, fixed = TRUE)
        }
    }
    if (!is.na(fmt$gap) && nzchar(fmt$gap) && fmt$gap != "-" &&
        utyp %in% c("DNA", "RNA", "AA", "PROTEIN")) {
        seqs <- gsub(fmt$gap, "-", seqs, fixed = TRUE)
    }

    .as_xstringset(seqs, typ)
}

## Strip NEXUS [ ... ] comments. Comments may span lines and nest; text
## inside single/double quotes is copied verbatim. Newlines are preserved so
## that the line structure of the file survives comment removal.
.nx_strip_comments <- function(x) {
    txt <- paste(x, collapse = "\n")
    ch <- strsplit(txt, "")[[1L]]
    n <- length(ch)
    if (!n) return("")
    out <- character(n)
    state <- "text"
    depth <- 0L
    quote <- ""
    i <- 1L
    while (i <= n) {
        c <- ch[i]
        nxt <- if (i < n) ch[i + 1L] else ""
        if (state == "comment") {
            if (c == "[") {
                depth <- depth + 1L
            } else if (c == "]") {
                depth <- depth - 1L
                if (depth <= 0L) state <- "text"
            }
            if (c == "\n" || c == "\r") out[i] <- c
        } else if (state == "quote") {
            out[i] <- c
            if (c == quote) {
                if (nzchar(nxt) && nxt == quote) {
                    i <- i + 1L
                    out[i] <- nxt
                } else {
                    state <- "text"
                }
            }
        } else {
            if (c == "[") {
                state <- "comment"
                depth <- 1L
            } else if (c == "'" || c == '"') {
                state <- "quote"
                quote <- c
                out[i] <- c
            } else {
                out[i] <- c
            }
        }
        i <- i + 1L
    }
    paste0(out, collapse = "")
}

## Split NEXUS text into semicolon-terminated statements, ignoring
## semicolons that appear inside quotes.
.nx_statements <- function(txt) {
    ch <- strsplit(txt, "")[[1L]]
    n <- length(ch)
    res <- character()
    cur <- character()
    quote <- ""
    i <- 1L
    while (i <= n) {
        c <- ch[i]
        nxt <- if (i < n) ch[i + 1L] else ""
        if (nzchar(quote)) {
            cur <- c(cur, c)
            if (c == quote) {
                if (nzchar(nxt) && nxt == quote) {
                    i <- i + 1L
                    cur <- c(cur, nxt)
                } else {
                    quote <- ""
                }
            }
        } else if (c == "'" || c == '"') {
            quote <- c
            cur <- c(cur, c)
        } else if (c == ";") {
            s <- trimws(paste0(cur, collapse = ""))
            if (nzchar(s)) res <- c(res, s)
            cur <- character()
        } else {
            cur <- c(cur, c)
        }
        i <- i + 1L
    }
    s <- trimws(paste0(cur, collapse = ""))
    if (nzchar(s)) res <- c(res, s)
    res
}

## Group statements by BEGIN/END block (block names are uppercased).
.nx_blocks <- function(stmts) {
    blocks <- list()
    current <- ""
    for (s in stmts) {
        if (grepl("^BEGIN\\s+\\S+\\s*$", s, ignore.case = TRUE, perl = TRUE)) {
            current <- toupper(trimws(sub("^BEGIN\\s+", "", s,
                                          ignore.case = TRUE, perl = TRUE)))
            if (!(current %in% names(blocks))) blocks[[current]] <- character()
        } else if (grepl("^END\\s*$", s, ignore.case = TRUE, perl = TRUE)) {
            current <- ""
        } else if (nzchar(current)) {
            blocks[[current]] <- c(blocks[[current]], s)
        }
    }
    blocks
}

## First "KEY = integer" found in the given statements (NA if none).
.nx_dim <- function(stmts, key) {
    pat <- paste0("\\b", key, "\\s*=\\s*(\\d+)")
    for (s in stmts) {
        m <- regmatches(s, regexec(pat, s, ignore.case = TRUE, perl = TRUE))[[1L]]
        if (length(m) >= 2L) return(suppressWarnings(as.integer(m[2L])))
    }
    NA_integer_
}

## Parse the FORMAT command(s) of a sequence block.
.nx_format <- function(stmts) {
    fmt <- list(datatype = NA_character_, gap = NA_character_,
                missing = NA_character_, matchchar = NA_character_,
                interleave = FALSE, nolabels = FALSE)
    fs <- stmts[grepl("^FORMAT\\b", stmts, ignore.case = TRUE, perl = TRUE)]
    s <- if (length(fs)) paste(fs, collapse = "\n") else ""
    if (!nzchar(s)) return(fmt)
    kv <- function(key) {
        pat <- paste0("\\b", key, "\\s*=\\s*(\\S+)")
        m <- regmatches(s, regexec(pat, s, ignore.case = TRUE, perl = TRUE))[[1L]]
        if (length(m) >= 2L) m[2L] else NA_character_
    }
    fmt$datatype <- toupper(kv("DATATYPE"))
    fmt$gap <- kv("GAP")
    fmt$missing <- kv("MISSING")
    fmt$matchchar <- kv("MATCHCHAR")
    if (grepl("\\bINTERLEAVE(?:D)?\\s*=\\s*YES\\b", s,
              ignore.case = TRUE, perl = TRUE)) fmt$interleave <- TRUE
    if (grepl("\\bINTERLEAVE(?:D)?\\s*=\\s*NO\\b", s,
              ignore.case = TRUE, perl = TRUE)) fmt$interleave <- FALSE
    fmt$nolabels <- grepl("\\bNOLABELS\\b", s, ignore.case = TRUE, perl = TRUE)
    fmt
}

## Return the non-empty data lines of every MATRIX command.
.nx_matrix_rows <- function(stmts) {
    ms <- stmts[grepl("^MATRIX\\b", stmts, ignore.case = TRUE, perl = TRUE)]
    lapply(ms, function(s) {
        body <- sub("^MATRIX\\b", "", s, ignore.case = TRUE, perl = TRUE)
        lines <- trimws(strsplit(body, "\n", fixed = TRUE)[[1L]])
        lines[nzchar(lines)]
    })
}

## Whitespace-separated tokens with quote handling; doubled quotes are
## unescaped to a single quote and surrounding quotes are removed.
.nx_tokenize <- function(s) {
    ch <- strsplit(s, "")[[1L]]
    n <- length(ch)
    out <- character()
    cur <- character()
    quote <- ""
    have <- FALSE
    i <- 1L
    while (i <= n) {
        c <- ch[i]
        if (nzchar(quote)) {
            if (c == quote) {
                if (i < n && ch[i + 1L] == quote) {
                    cur <- c(cur, quote)
                    i <- i + 2L
                    next
                }
                quote <- ""
            } else {
                cur <- c(cur, c)
            }
            have <- TRUE
        } else if (c == "'" || c == '"') {
            quote <- c
            have <- TRUE
        } else if (grepl("\\s", c)) {
            if (have || length(cur)) out <- c(out, paste0(cur, collapse = ""))
            cur <- character()
            have <- FALSE
        } else {
            cur <- c(cur, c)
            have <- TRUE
        }
        i <- i + 1L
    }
    if (have || length(cur)) out <- c(out, paste0(cur, collapse = ""))
    out
}

## Concatenate matrix fragments. Labelled rows (and interleaved blocks that
## repeat labels) accumulate under their taxon; unlabelled rows are assigned
## by position within each MATRIX command, cycling every `nseq` rows.
##
## In labelled mode a row with at least two tokens always carries a taxon
## label in its first token. When TAXLABELS are present that label must be one
## of them: an unknown label is an input error and must not silently become a
## continuation of the previous taxon. Single-token rows are fragment lines
## and keep appending to the current taxon (wrapped/interleaved sequences).
.nx_assemble <- function(taxlabels, row_blocks, nolabels, nseq, file = NULL) {
    seqs <- if (length(taxlabels)) {
        stats::setNames(rep("", length(taxlabels)), taxlabels)
    } else {
        character()
    }
    current <- NA_character_
    where <- if (is.null(file)) "" else paste0(" in '", file, "'")
    for (rows in row_blocks) {
        if (nolabels) {
            pos <- 0L
            for (r in rows) {
                pos <- pos + 1L
                idx <- ((pos - 1L) %% nseq) + 1L
                seqs[idx] <- paste0(seqs[idx], gsub("\\s+", "", r))
                current <- names(seqs)[idx]
            }
        } else {
            for (r in rows) {
                toks <- .nx_tokenize(r)
                if (!length(toks)) next
                if (length(toks) >= 2L) {
                    ## labelled row: the first token is the taxon label
                    nm <- toks[1L]
                    if (length(taxlabels) && !(nm %in% taxlabels)) {
                        stop("NEXUS MATRIX has unknown taxon label '", nm,
                             "' not present in TAXLABELS", where,
                             call. = FALSE)
                    }
                    if (!(nm %in% names(seqs))) {
                        seqs <- c(seqs, stats::setNames("", nm))
                    }
                    seqs[nm] <- paste0(seqs[nm], paste0(toks[-1L], collapse = ""))
                    current <- nm
                } else {
                    ## single-token row: fragment continuing the current taxon
                    frag <- gsub("\\s+", "", r)
                    if (is.na(current)) {
                        nm <- paste0("seq", length(seqs) + 1L)
                        seqs <- c(seqs, stats::setNames(frag, nm))
                        current <- nm
                    } else {
                        seqs[current] <- paste0(seqs[current], frag)
                    }
                }
            }
        }
    }
    seqs
}

##' Write a NEXUS sequence alignment file
##'
##' Writes a NEXUS file with TAXA and CHARACTERS blocks containing the
##' aligned sequences. Sequences must have equal width. Taxon labels are
##' quoted with single quotes when needed (names containing whitespace,
##' apostrophes or other characters that are not safe unquoted). The
##' output can be read back with \code{nexus_read()} or \code{seq_read()}.
##' Only sequence blocks are written; phylogenetic trees belong to
##' \pkg{treeio}.
##'
##' @param x an aligned \code{XStringSet} object
##' @param outfile output file; gzip/bzip2/xz compression is handled by
##'   file extension
##' @param layout one of "sequential" (one line per taxon) or
##'   "interleaved" (blocks of \code{width} characters with repeated labels)
##' @param width block width for interleaved output; must be a positive
##'   integer (non-integer values such as 2.5 are rejected)
##' @return None (invisibly)
##' @export
##' @author Guangchuang Yu
##' @examples
##' x <- Biostrings::DNAStringSet(c(a = "ACGT", b = "TTTT"))
##' f <- tempfile(fileext = ".nex")
##' nexus_write(x, f)
##' nexus_read(f)
nexus_write <- function(x, outfile, layout = c("sequential", "interleaved"),
                        width = 60) {
    layout <- match.arg(layout)
    if (!methods::is(x, "XStringSet")) {
        stop("nexus_write(): 'x' must be an XStringSet object", call. = FALSE)
    }
    if (length(x) == 0L) {
        stop("nexus_write(): cannot write an empty alignment", call. = FALSE)
    }
    if (length(unique(Biostrings::width(x))) != 1L) {
        stop("nexus_write(): aligned sequences of equal width are required",
             call. = FALSE)
    }
    if (!is.numeric(width) || length(width) != 1L || is.na(width) ||
        !is.finite(width) || width < 1 || width != trunc(width)) {
        stop("nexus_write(): 'width' must be a positive integer", call. = FALSE)
    }
    width <- as.integer(width)

    x <- .ensure_names(x)
    nms <- names(x)
    if (anyDuplicated(nms)) {
        stop("nexus_write(): NEXUS taxon labels must be unique", call. = FALSE)
    }
    nchar_seq <- Biostrings::width(x)[1L]
    datatype <- .nx_output_datatype(x)
    qnms <- vapply(nms, .nx_quote_label, character(1L), USE.NAMES = FALSE)
    seqs <- as.character(x)

    con <- .seq_connection(outfile, "w")
    on.exit(close(con))

    writeLines("#NEXUS", con)
    writeLines("BEGIN TAXA;", con)
    writeLines(sprintf("    DIMENSIONS NTAX=%d;", length(x)), con)
    writeLines("    TAXLABELS", con)
    lab_lines <- paste0("        ", qnms)
    lab_lines[length(lab_lines)] <- paste0(lab_lines[length(lab_lines)], " ;")
    writeLines(lab_lines, con)
    writeLines("END;", con)

    writeLines("BEGIN CHARACTERS;", con)
    writeLines(sprintf("    DIMENSIONS NCHAR=%d;", nchar_seq), con)
    writeLines(sprintf("    FORMAT DATATYPE=%s GAP=- MISSING=?;", datatype), con)
    writeLines("    MATRIX", con)

    if (layout == "sequential") {
        for (i in seq_along(seqs)) {
            writeLines(paste0("        ", qnms[i], " ", seqs[i]), con)
        }
    } else {
        from <- seq(1L, nchar_seq, by = width)
        for (b in seq_along(from)) {
            if (b > 1L) writeLines("", con)
            f <- from[b]
            t <- min(f + width - 1L, nchar_seq)
            for (i in seq_along(seqs)) {
                writeLines(paste0("        ", qnms[i], " ",
                                  substring(seqs[i], f, t)), con)
            }
        }
    }

    writeLines("    ;", con)
    writeLines("END;", con)
    invisible(NULL)
}

.nx_output_datatype <- function(x) {
    if (methods::is(x, "DNAStringSet")) return("DNA")
    if (methods::is(x, "RNAStringSet")) return("RNA")
    if (methods::is(x, "AAStringSet")) return("PROTEIN")
    "STANDARD"
}

.nx_quote_label <- function(label) {
    if (nzchar(label) && grepl("^[A-Za-z_][A-Za-z0-9_.]*$", label)) {
        return(label)
    }
    paste0("'", gsub("'", "''", label, fixed = TRUE), "'")
}
