##' replace character for example from '-' to 'N' of fasta sequence that only applied inside sequence
##' any '-' character at start/end of the sequence (aligned seqs may contains '-' at prefix/suffix) will not be replaced
##' 
##'
##' 
##' @title replaceInside
##' @param fasfile fasta file
##' @param from character to be replaced, '-' by default
##' @param to replace 'from' to 'to', 'N' by default
##' @param outfile output file
##' @return XStringSet of the same class as the input
##' @export
##' @author Guangchuang Yu
replaceInside <- function(fasfile, from="-", to="N", outfile=NULL) {
    fas <- fa_read(fasfile)
    fas_replaced <- replaceInside.XStringSet(fas, from, to)
    if (is.null(outfile)) {
        outfile <- .replaced_filename(fasfile)
    }
    fa_write(fas_replaced, outfile)
    invisible(fas_replaced)
}

## only rewrite the basename extension; never overwrite the input file when
## outfile is not given
.replaced_filename <- function(path) {
    bn <- basename(path)
    bn <- sub("^([^.]+)(\\..+)?$", paste0("\\1_replaced", "\\2"), bn)
    file.path(dirname(path), bn)
}

replaceInside.XStringSet <- function(x, from, to) {
    strings <- vapply(seq_along(x), function(i) {
        replaceInside.character(toString(x[i]), from=from, to=to)
    }, character(1))
    names(strings) <- names(x)
    if (inherits(x, "DNAStringSet")) {
        Biostrings::DNAStringSet(strings)
    } else if (inherits(x, "RNAStringSet")) {
        Biostrings::RNAStringSet(strings)
    } else if (inherits(x, "AAStringSet")) {
        Biostrings::AAStringSet(strings)
    } else {
        Biostrings::BStringSet(strings)
    }
}

## kept for backwards compatibility with callers of the old internal name
replaceInside.DNAStringSet <- function(x, from, to) {
    replaceInside.XStringSet(x, from, to)
}

replaceInside.character <- function(x, from="-", to="N") {
    ## Replace `from` only between the first and last character that is not
    ## `from`; leading/trailing runs are preserved. Uses fixed matching and
    ## a single linear scan (no repeated whole-string gsub).
    ##
    ## > replaceInside.character("----ABC--ABDC---EDFFF---")
    ## [1] "----ABCNNABDCNNNEDFFF---"
    
    if (!nzchar(from)) return(x)
    chars <- strsplit(x, "", fixed=TRUE)[[1]]
    n <- length(chars)
    if (n == 0L) return(x)
    k <- nchar(from)
    
    if (k == 1L) {
        r <- rle(chars == from)
        lead <- if (isTRUE(r$values[1])) r$lengths[1] else 0L
        trail <- if (isTRUE(r$values[length(r$values)])) {
            r$lengths[length(r$values)]
        } else 0L
    } else {
        starts_at <- function(p) {
            if (p + k - 1L > n) return(FALSE)
            paste0(chars[p:(p + k - 1L)], collapse="") == from
        }
        lead <- 0L
        while (starts_at(lead + 1L)) lead <- lead + k
        trail <- 0L
        while (n - trail - k >= 0L && starts_at(n - trail - k + 1L)) {
            trail <- trail + k
        }
    }
    if (lead + trail >= n) return(x)
    
    seg <- paste0(chars[(lead + 1L):(n - trail)], collapse="")
    paste0(strrep(from, lead %/% k),
           gsub(from, to, seg, fixed=TRUE),
           strrep(from, trail %/% k))
}
