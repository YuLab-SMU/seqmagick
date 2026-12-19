##' Convert sequences to an ape DNAbin object
##'
##' This is the seqmagick-to-ape bridge for nucleotide sequences. It accepts
##' Biostrings \code{XStringSet} objects (in particular \code{DNAStringSet}
##' and \code{BStringSet}), character vectors of nucleotide sequences, and
##' objects that are already \code{ape::DNAbin} (returned unchanged).
##'
##' Sequence names are preserved. Gaps (\code{-}) and IUPAC ambiguity codes
##' (e.g. \code{N}, \code{R}, \code{Y}) are passed through unchanged; ape
##' stores them internally in its raw encoding and
##' \code{as_xstringset()} restores them.
##'
##' Protein input is rejected loudly: \code{AAStringSet} and
##' \code{ape::AAbin} raise an error rather than being silently interpreted
##' as nucleotides. For \code{RNAStringSet} input, \code{U} is converted to
##' \code{T} (both upper and lower case) and a warning is issued, because
##' \code{DNAbin} has no \code{U} symbol; sequence names are kept.
##'
##' @param x a Biostrings \code{XStringSet}, a character vector of
##'   nucleotide sequences, or an \code{ape::DNAbin} object.
##' @param ... additional arguments (currently ignored).
##' @return an \code{ape::DNAbin} object. An empty input yields an empty
##'   \code{DNAbin} (list form).
##' @seealso \code{\link{as.aabin}}, \code{\link{as_xstringset}}
##' @export
##' @author Guangchuang Yu
as.dnabin <- function(x, ...) {
    .check_ape("as.dnabin")

    if (inherits(x, "DNAbin")) {
        return(x)
    }
    if (inherits(x, "AAbin")) {
        stop("as.dnabin(): 'AAbin' input is protein, not nucleotide; ",
             "refusing to convert to DNAbin.", call. = FALSE)
    }
    if (methods::is(x, "AAStringSet")) {
        stop("as.dnabin(): 'AAStringSet' input is protein, not nucleotide; ",
             "refusing to convert to DNAbin.", call. = FALSE)
    }

    if (methods::is(x, "XStringSet")) {
        seqs <- as.character(x)
        if (methods::is(x, "RNAStringSet")) {
            warning("as.dnabin(): RNAStringSet input; U was converted to T ",
                    "to create a DNAbin (names preserved).", call. = FALSE)
            seqs <- chartr("Uu", "Tt", seqs)
        }
    } else if (is.character(x)) {
        seqs <- x
    } else {
        stop("as.dnabin(): unsupported input class '",
             paste(class(x), collapse = "/"), "'.", call. = FALSE)
    }

    .char_to_dnabin(seqs)
}

##' Convert sequences to an ape AAbin object
##'
##' This is the seqmagick-to-ape bridge for protein sequences. It accepts
##' \code{AAStringSet}, \code{BStringSet} objects holding protein letters,
##' character vectors of protein sequences, and objects that are already
##' \code{ape::AAbin} (returned unchanged).
##'
##' Sequence names are preserved. Gaps (\code{-}), the unknown-residue
##' marker \code{X}, and \code{?} are all accepted by ape's \code{AAbin}
##' raw encoding. Nucleic-acid input (\code{DNAStringSet},
##' \code{RNAStringSet}, \code{ape::DNAbin}) is rejected with a clear error
##' rather than being silently treated as protein.
##'
##' @param x a Biostrings \code{AAStringSet} or \code{BStringSet}, a
##'   character vector of protein sequences, or an \code{ape::AAbin} object.
##' @param ... additional arguments (currently ignored).
##' @return an \code{ape::AAbin} object. An empty input yields an empty
##'   \code{AAbin} (list form).
##' @seealso \code{\link{as.dnabin}}, \code{\link{as_xstringset}}
##' @export
##' @author Guangchuang Yu
as.aabin <- function(x, ...) {
    .check_ape("as.aabin")

    if (inherits(x, "AAbin")) {
        return(x)
    }
    if (inherits(x, "DNAbin")) {
        stop("as.aabin(): 'DNAbin' input is nucleic acid, not protein; ",
             "refusing to convert to AAbin.", call. = FALSE)
    }
    if (methods::is(x, "DNAStringSet") || methods::is(x, "RNAStringSet")) {
        stop("as.aabin(): '", class(x)[1L], "' input is nucleic acid, ",
             "not protein; refusing to convert to AAbin.", call. = FALSE)
    }

    if (methods::is(x, "XStringSet") || is.character(x)) {
        seqs <- if (is.character(x)) x else as.character(x)
    } else {
        stop("as.aabin(): unsupported input class '",
             paste(class(x), collapse = "/"), "'.", call. = FALSE)
    }

    .char_to_aabin(seqs)
}

##' Convert sequences to a Biostrings XStringSet
##'
##' This is the ape-to-seqmagick bridge (and the inverse of
##' \code{\link{as.dnabin}} / \code{\link{as.aabin}}). It accepts
##' \code{ape::DNAbin}, \code{ape::AAbin}, character vectors, character
##' matrices (one sequence per row) and lists of character vectors. Objects
##' that are already a Biostrings \code{XStringSet} are returned unchanged.
##'
##' With \code{type = "auto"} the output class is inferred from the input:
##' \code{DNAbin} yields \code{DNAStringSet}, \code{AAbin} yields
##' \code{AAStringSet}, and character input is classified with
##' \code{guess_sequence_type()} (from the combined sequences). For empty
##' character input with \code{type = "auto"} an empty \code{DNAStringSet}
##' is returned as a predictable default.
##'
##' Explicit \code{type} values are \code{"DNA"}, \code{"RNA"},
##' \code{"AA"} and \code{"unknown"} (case-insensitive; \code{"protein"}
##' is an alias for \code{"AA"}). For \code{"RNA"}, \code{T} is mapped to
##' \code{U} because \code{RNAStringSet} does not accept \code{T}. For
##' \code{"DNA"} and \code{"RNA"}, \code{?} is mapped to \code{N} (with a
##' warning) because neither accepts \code{?}; for \code{"AA"}, \code{?}
##' is mapped to \code{X} (with a warning). Gaps (\code{-}), IUPAC
##' ambiguity codes and letter case are preserved.
##'
##' Both the list and matrix internal representations of ape bins are
##' handled, and sequence names are preserved whenever present.
##'
##' @param x an \code{ape::DNAbin}, \code{ape::AAbin}, \code{XStringSet},
##'   character vector, character matrix or list of sequences.
##' @param type one of \code{"auto"}, \code{"DNA"}, \code{"RNA"},
##'   \code{"AA"} or \code{"unknown"} (case-insensitive).
##' @return a Biostrings \code{XStringSet}: \code{DNAStringSet},
##'   \code{RNAStringSet}, \code{AAStringSet} or \code{BStringSet}.
##' @seealso \code{\link{as.dnabin}}, \code{\link{as.aabin}}
##' @export
##' @author Guangchuang Yu
as_xstringset <- function(x, type = "auto") {
    if (methods::is(x, "XStringSet")) {
        return(x)
    }

    type <- .normalize_type(type)
    is_auto <- identical(type, "AUTO")

    if (inherits(x, "DNAbin") || inherits(x, "AAbin")) {
        .check_ape("as_xstringset")
        seqs <- .bin_to_chars(x)
        if (is_auto) {
            type <- if (inherits(x, "DNAbin")) "DNA" else "AA"
        }
    } else if (is.character(x) || is.list(x)) {
        seqs <- .char_input_to_named(x)
        if (is_auto) {
            type <- if (!length(seqs)) {
                "DNA"
            } else {
                toupper(guess_sequence_type(paste0(seqs, collapse = "")))
            }
        }
    } else {
        stop("as_xstringset(): unsupported input class '",
             paste(class(x), collapse = "/"), "'.", call. = FALSE)
    }

    .make_xstringset(seqs, type)
}

## ------------------------------------------------------------------------
## internal helpers
## ------------------------------------------------------------------------

.check_ape <- function(fun) {
    if (!requireNamespace("ape", quietly = TRUE)) {
        stop("Package 'ape' is required by ", fun,
             "(); install it with install.packages('ape').", call. = FALSE)
    }
}

.char_to_dnabin <- function(seqs) {
    if (!length(seqs)) {
        return(ape::as.DNAbin(list()))
    }
    nms <- names(seqs)
    lst <- strsplit(unname(seqs), "", fixed = TRUE)
    if (!is.null(nms)) {
        names(lst) <- nms
    }
    ape::as.DNAbin(lst)
}

.char_to_aabin <- function(seqs) {
    if (!length(seqs)) {
        return(ape::as.AAbin(list()))
    }
    nms <- names(seqs)
    lst <- strsplit(unname(seqs), "", fixed = TRUE)
    if (!is.null(nms)) {
        names(lst) <- nms
    }
    ape::as.AAbin(lst)
}

.normalize_type <- function(type) {
    if (length(type) != 1L || is.na(type)) {
        stop("as_xstringset(): 'type' must be a single non-missing string.",
             call. = FALSE)
    }
    key <- tolower(as.character(type))
    map <- c(
        "auto" = "AUTO",
        "dna" = "DNA", "nt" = "DNA", "nucleotide" = "DNA",
        "rna" = "RNA",
        "aa" = "AA", "protein" = "AA", "prot" = "AA",
        "unknown" = "UNKNOWN", "b" = "UNKNOWN", "other" = "UNKNOWN"
    )
    if (!key %in% names(map)) {
        stop("as_xstringset(): unsupported type '", type,
             "'; use one of 'auto', 'DNA', 'RNA', 'AA', 'unknown'.",
             call. = FALSE)
    }
    unname(map[[key]])
}

## decode a DNAbin/AAbin (list, matrix or vector form) to a named character
## vector of complete sequences
.bin_to_chars <- function(x) {
    ## base::as.character dispatches to ape's as.character.DNAbin/AAbin
    ch <- as.character(x)
    if (is.list(ch)) {
        seqs <- vapply(ch, function(z) paste0(as.character(z), collapse = ""),
                       character(1L))
        nms <- names(ch)
    } else if (is.matrix(ch)) {
        seqs <- character(nrow(ch))
        for (i in seq_len(nrow(ch))) {
            seqs[i] <- paste0(ch[i, ], collapse = "")
        }
        nms <- rownames(ch)
    } else if (is.character(ch)) {
        seqs <- paste0(ch, collapse = "")
        nms <- names(ch)
        if (is.null(nms)) {
            nms <- names(x)
        }
    } else {
        stop("as_xstringset(): cannot decode bin object.", call. = FALSE)
    }
    names(seqs) <- nms
    seqs
}

## character vector / matrix / list -> named character vector of sequences
.char_input_to_named <- function(x) {
    if (is.matrix(x)) {
        seqs <- character(nrow(x))
        for (i in seq_len(nrow(x))) {
            seqs[i] <- paste0(x[i, ], collapse = "")
        }
        names(seqs) <- rownames(x)
    } else if (is.list(x)) {
        seqs <- vapply(x, function(z) paste0(as.character(z), collapse = ""),
                       character(1L))
        names(seqs) <- names(x)
    } else {
        seqs <- x
    }
    seqs
}

.make_xstringset <- function(seqs, type) {
    nms <- names(seqs)

    if (type %in% c("DNA", "RNA")) {
        seqs <- .map_invalid_nucleotides(seqs, type, "as_xstringset()")
        if (type == "RNA") {
            seqs <- chartr("Tt", "Uu", seqs)
        }
    } else if (type == "AA") {
        bad <- grepl("?", seqs, fixed = TRUE)
        if (any(bad)) {
            warning("as_xstringset(): AAStringSet does not allow '?'; ",
                    "mapped '?' to 'X'.", call. = FALSE)
            seqs[bad] <- gsub("?", "X", seqs[bad], fixed = TRUE)
        }
    }

    xx <- switch(type,
                 DNA = Biostrings::DNAStringSet(seqs),
                 RNA = Biostrings::RNAStringSet(seqs),
                 AA = Biostrings::AAStringSet(seqs),
                 UNKNOWN = Biostrings::BStringSet(seqs),
                 stop("as_xstringset(): internal type error.", call. = FALSE))
    if (!is.null(nms)) {
        names(xx) <- nms
    }
    xx
}
