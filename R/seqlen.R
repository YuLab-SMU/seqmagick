##' sequence length
##'
##'
##' @title seqlen
##' @param fasfile fasta file
##' @return numeric vector
##' @export
##' @author Guangchuang Yu
seqlen <- function(fasfile) {
    x <- fa_read(fasfile)
    lens <- nchar(gsub("-", "", as.character(x), fixed=TRUE))
    lens <- as.numeric(lens)
    names(lens) <- names(x)
    lens
}


##' summarize sequences in a fasta file
##'
##'
##' Compute number of sequences, length distribution, GC content and
##' proportion of ambiguous characters (anything other than A/C/G/T/U,
##' including gaps). For protein sequences GC content is reported as NA and
##' ambiguity counts characters outside the standard 20 amino acids.
##' @title fa_summary
##' @param x fasta file or XStringSet object
##' @return data.frame with one row: \code{n_seq}, \code{min_len},
##' \code{max_len}, \code{mean_len}, \code{GC_pct} and \code{ambiguous_pct}
##' @importFrom Biostrings width
##' @export
##' @author Guangchuang Yu
##' @examples
##' fa_file <- system.file("extdata/HA.fas", package="seqmagick")
##' fa_summary(fa_file)
fa_summary <- function(x) {
    if (is.character(x)) {
        x <- fa_read(x)
    }
    lens <- as.numeric(width(x))
    n <- length(x)
    if (n == 0L) {
        return(data.frame(n_seq=0,
                          min_len=NA_real_, max_len=NA_real_,
                          mean_len=NA_real_, GC_pct=NA_real_,
                          ambiguous_pct=NA_real_))
    }
    total <- sum(lens)
    cnt <- .sequence_letter_counts(x)

    ## A BStringSet has no declared alphabet. Match fa_read()'s auto
    ## detection using the full IUPAC nucleic alphabet plus common
    ## missing-data markers, so fa_summary(file) and
    ## fa_summary(fa_read(file, type="unknown")) agree.
    ## keep this in sync with guess_sequence_type() so a BStringSet and the
    ## same content read from a fasta file summarize identically.
    nucleic <- c("A", "C", "G", "T", "U", "N",
                 "R", "Y", "S", "W", "K", "M", "B", "D", "H", "V",
                 "X", "-", "+", ".", "?")
    is_protein <- inherits(x, "AAStringSet") ||
        (inherits(x, "BStringSet") && any(!names(cnt) %in% nucleic))

    if (is_protein) {
        ## GC content is meaningless for proteins; ambiguity is any
        ## character outside the standard 20 amino acids (including gaps).
        standard <- c("A", "C", "D", "E", "F", "G", "H", "I", "K", "L",
                      "M", "N", "P", "Q", "R", "S", "T", "V", "W", "Y")
        clean <- sum(cnt[intersect(standard, names(cnt))])
        gc_pct <- NA_real_
    } else {
        clean_letters <- c("A", "C", "G", "T", "U")
        clean <- sum(cnt[intersect(clean_letters, names(cnt))])
        gc <- sum(cnt[intersect(c("G", "C"), names(cnt))])
        gc_pct <- if (clean == 0) NA_real_ else round(100 * gc / clean, 2)
    }

    data.frame(n_seq=n,
               min_len=min(lens),
               max_len=max(lens),
               mean_len=round(mean(lens), 2),
               GC_pct=gc_pct,
               ambiguous_pct=if (total == 0) NA_real_
                             else round(100 * (total - clean) / total, 2))
}

.sequence_letter_counts <- function(x) {
    if (inherits(x, c("DNAStringSet", "RNAStringSet", "AAStringSet"))) {
        af <- Biostrings::alphabetFrequency(x, baseOnly=FALSE)
        cnt <- colSums(af)
        names(cnt) <- toupper(colnames(af))
        return(cnt)
    }
    ## BStringSet / unknown alphabet: count characters one sequence at a
    ## time and add the per-sequence tables up. Exploding the characters of
    ## every sequence into one big vector (the old strsplit/unlist approach)
    ## does not scale to large inputs.
    parts <- lapply(as.character(x), function(s) {
        ch <- strsplit(s, "", fixed=TRUE)[[1L]]
        ch <- ch[nzchar(ch)]
        if (!length(ch)) return(NULL)
        tb <- table(toupper(ch))
        setNames(as.numeric(tb), names(tb))
    })
    parts <- Filter(function(p) !is.null(p) && length(p), parts)
    if (!length(parts)) return(setNames(numeric(0), character(0)))
    nms <- sort(unique(unlist(lapply(parts, names), use.names=FALSE)))
    cnt <- setNames(numeric(length(nms)), nms)
    for (p in parts) cnt[names(p)] <- cnt[names(p)] + p
    cnt
}
