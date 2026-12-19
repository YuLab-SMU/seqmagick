##' hamming distances of sequences
##'
##'
##' @title bs_hamming
##' @param x BStringSet object
##' @param count_indel whether count indel or not
##' @param ... additional parameters
##' @return hamming distance
##' @importFrom utils setTxtProgressBar
##' @importFrom utils txtProgressBar
##' @export
##' @author Guangchuang Yu
##' @examples
##' \dontrun{
##' fa_file <- system.file("extdata/HA.fas", package="seqmagick")
##' x <- fa_read(fa_file)
##' ## align first 5 sequences, use `bs_aln(x)` to align all sequences
##' aln <- bs_aln(x[1:5])
##' bs_hamming(aln)
##' }
bs_hamming <- function(x, count_indel=FALSE, ...) {
    n <- length(x)
    if (n < 2) {
        stop("at least 2 sequences was expected...")
    }
    if (length(unique(width(x))) != 1) {
        stop("sequences must be aligned (equal length) before computing hamming distance...")
    }
    
    if (n == 2) {
        ## charVector_hamming() announces when indels are skipped; the
        ## multi-sequence branch is already silent, so keep the pairwise
        ## branch quiet too (return value / count_indel semantics unchanged).
        return(suppressMessages(
            str_hamming(toString(x[1]), toString(x[2]), count_indel, ...)))
    }
    
    seqs <- do.call(rbind, strsplit(as.character(x), "", fixed=TRUE))
    res <- matrix(0, nrow=n, ncol=n, dimnames=list(names(x), names(x)))
    
    ## a progress bar is only useful in an interactive session; stay quiet
    ## in scripts/tests
    show_progress <- interactive()
    if (show_progress) pb <- txtProgressBar(min=0, max=n*(n-1)/2, style=3)
    cnt <- 0
    for (i in 2:n) {
        for (j in seq_len(i-1)) {
            if (show_progress) {
                cnt <- cnt + 1
                setTxtProgressBar(pb, cnt)
            }
            d <- suppressMessages(charVector_hamming(seqs[i, ], seqs[j, ],
                                                      count_indel, ...))
            res[i, j] <- d
            res[j, i] <- d
        }
    }
    if (show_progress) close(pb)
    res
}

str_hamming <- function(seq1, seq2, count_indel=FALSE, ...) {
    if (length(seq1) == 1L && length(seq2) == 1L) {
        n1 <- nchar(seq1)
        n2 <- nchar(seq2)
        if (n1 != n2) {
            stop("sequences must be aligned (equal length) before computing hamming distance...")
        }
        if (n1 == 0L) return(0L)
        seq1 <- substring(seq1, 1:n1, 1:n1)
        seq2 <- substring(seq2, 1:n2, 1:n2)
    }
    
    if (length(seq1) != length(seq2)) {
        stop("sequences must be aligned (equal length) before computing hamming distance...")
    }
    if (length(seq1) > 1L && length(seq2) > 1L) {
        return(charVector_hamming(seq1, seq2, count_indel, ...))
    }
    stop("seq1 and seq2 should be character of equal length...")
}

charVector_hamming <- function(seq1, seq2, count_indel=FALSE,
                               type="mapping", threshold=0.3) {
    if (length(seq1) != length(seq2)) {
        stop("sequences must be aligned (equal length) before computing hamming distance...")
    }
    type <- match.arg(type, c("mapping", "alignment"))
    ## mapping for mapping short read to long sequence
    ## alignment for aligning sequences of similar lengths
    
    ## for mapping: gap will not be counted in the overlap unless the
    ## overlap is small compared with the two sequences
    if (type == "mapping") {
        n1 <- seq1 != '-'
        n2 <- seq2 != '-'
        nn <- min(sum(n1), sum(n2))
        if (nn > 0 && sum(n1 & n2)/nn < threshold) {
            count_indel <- TRUE
        }
    }
    
    ii <- which(seq1 != seq2)
    
    if (!count_indel) {
        message("--> indel will not count...")
        ii <- ii[seq1[ii] != '-' & seq2[ii] != '-']
    }
    
    length(ii)
}
