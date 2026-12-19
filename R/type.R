##' Guess sequence type from a sequence string or a FASTA file
##'
##' Accepts a literal sequence (a single string or a character vector of
##' sequence lines) or the path to a (possibly compressed) FASTA file. For a
##' file only the first complete FASTA record is read, so large files are not
##' loaded into memory.
##'
##' @param string a sequence string or a path to a FASTA file
##' @return one of "DNA", "RNA" or "AA"
##' @keywords internal
guess_sequence_type <- function(string) {
    seq <- .type_input_sequence(string)
    a <- strsplit(toupper(seq), "")[[1L]]
    a <- a[nzchar(a)]
    if (!length(a)) {
        stop("no sequence found; cannot guess sequence type", call. = FALSE)
    }

    ## Full IUPAC nucleotide alphabet (ambiguity codes plus the common
    ## missing/gap placeholders). Protein-specific letters rule out amino
    ## acids: they never occur in nucleotide data but frequently occur in
    ## protein sequences that otherwise contain T/U.
    iupac <- c("A", "C", "G", "T", "U", "R", "Y", "S", "W", "K",
               "M", "B", "D", "H", "V", "N", "X", "-", "+", ".", "?")
    protein_only <- c("E", "F", "I", "L", "P", "Q", "Z", "J", "O")

    if (any(a %in% protein_only)) {
        return("AA")
    }
    if (mean(a %in% iupac) > 0.9) {
        has_t <- any(a %in% "T")
        has_u <- any(a %in% "U")
        if (has_u && !has_t) return("RNA")
        return("DNA")
    }

    "AA"
}

## turn the guess input into one compact sequence string
.type_input_sequence <- function(x) {
    if (is.character(x) && length(x) == 1L && !is.na(x) && file.exists(x)) {
        return(.read_first_fasta_record(x))
    }
    x <- x[!is.na(x)]
    paste0(gsub("\\s+", "", x), collapse = "")
}

## stream the first complete FASTA record (header excluded) without
## reading the rest of the file
.read_first_fasta_record <- function(file) {
    con <- .seq_connection(file, "r")
    on.exit(close(con))
    pieces <- character()
    seen_header <- FALSE
    repeat {
        line <- readLines(con, n = 1L, warn = FALSE)
        if (!length(line)) break
        if (startsWith(line, ">")) {
            if (seen_header) break
            seen_header <- TRUE
            next
        }
        line <- trimws(line)
        if (nzchar(line)) pieces <- c(pieces, line)
    }
    if (!length(pieces)) {
        stop("no sequence found in '", basename(file),
             "'; cannot guess sequence type", call. = FALSE)
    }
    paste0(pieces, collapse = "")
}

## build the right XStringSet from named sequences and a type label
.as_xstringset <- function(seqs, type = "auto") {
    if (length(seqs) == 0L) {
        stop("no sequence found; cannot build XStringSet", call. = FALSE)
    }
    type <- as.character(type)[1L]
    if (is.na(type) || tolower(type) %in% c("auto", "")) {
        type <- guess_sequence_type(seqs[1L])
    }
    type <- toupper(type)
    if (type %in% c("DNA", "RNA")) {
        seqs <- .map_invalid_nucleotides(seqs, type)
    }
    switch(type,
           DNA = DNAStringSet(seqs),
           RNA = RNAStringSet(seqs),
           AA  = AAStringSet(seqs),
           PROTEIN = AAStringSet(seqs),
           UNKNOWN = BStringSet(seqs),
           BStringSet(seqs))
}

## Replace characters that Biostrings DNA/RNA alphabets do not accept.
## Returns the (possibly modified) sequence strings; warns when anything
## was changed so the user knows the stored sequence is not byte-identical.
.map_invalid_nucleotides <- function(seqs, type, context = "") {
    prefix <- if (nzchar(context)) paste0(context, ": ") else ""
    has_x <- grepl("[Xx]", seqs)
    if (any(has_x)) {
        warning(prefix, "sequence contains 'X', which is not a valid ",
                type, " character; mapped 'X' to 'N'.", call. = FALSE)
        seqs[has_x] <- gsub("[Xx]", "N", seqs[has_x])
    }
    has_q <- grepl("?", seqs, fixed = TRUE)
    if (any(has_q)) {
        warning(prefix, "sequence contains '?', which is not a valid ",
                type, " character; mapped '?' to 'N'.", call. = FALSE)
        seqs[has_q] <- gsub("?", "N", seqs[has_q], fixed = TRUE)
    }
    seqs
}
