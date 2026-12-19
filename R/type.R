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

    freq1 <- mean(a %in% c("A", "C", "G", "T", "X", "N", "-"))
    freq2 <- mean(a %in% c("A", "C", "G", "T", "N"))
    if (freq1 > 0.9 && freq2 > 0) {
        return("DNA")
    }

    freq3 <- mean(a %in% c("A", "C", "G", "U", "X", "N", "-"))
    freq4 <- mean(a %in% "T")
    freq5 <- mean(a %in% "U")
    if (freq3 > 0.9 && freq4 == 0 && freq5 > 0) {
        return("RNA")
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
    switch(type,
           DNA = DNAStringSet(seqs),
           RNA = RNAStringSet(seqs),
           AA  = AAStringSet(seqs),
           PROTEIN = AAStringSet(seqs),
           UNKNOWN = BStringSet(seqs),
           BStringSet(seqs))
}
