##' fasta filter by searching pattern
##'
##' 
##' @title fa_filter
##' @param fasfile input fasta file
##' @param pattern keyword for filter
##' @param by one of 'description' and 'sequence'
##' @param ignore.case logical
##' @param outfile output file
##' @param type one of 'interleaved' and 'sequential'
##' @return BStringSet object
##' @export
##' @author Guangchuang Yu
fa_filter <- function(fasfile, pattern, by='description', ignore.case=FALSE,
                      outfile=NULL, type="interleaved") {
    
    fas <- fa_read(fasfile)
    
    res <- bs_filter(fas, pattern, by, ignore.case)
    
    if (!is.null(outfile)) {
        fa_write(res, outfile, type)
    }
    
    invisible(res)
}

##' biological sequence filter by searching pattern
##'
##' 
##' When nothing matches, a message is emitted and an empty XStringSet of
##' the same class (names preserved) is returned instead of NULL, so
##' downstream code can rely on a predictable return value.
##' @title bs_filter
##' @param x BStringSet object
##' @param pattern keyword for filter
##' @param by one of 'description' and 'sequence'
##' @param ignore.case logical
##' @return XStringSet object (possibly of length 0)
##' @export
##' @author Guangchuang Yu
##' @examples
##' fa_file <- system.file("extdata/HA.fas", package="seqmagick")
##' x <- fa_read(fa_file)
##' bs_filter(x, 'ATGAAAGTAAAA', by='sequence')
bs_filter <- function(x, pattern, by='description', ignore.case=FALSE) {
    by <- match.arg(by, c("description", "sequence"))
    
    if (by == 'description') {
        if (is.null(names(x))) {
            stop("names(x) is required when by='description'...")
        }
        ## names are descriptions: keep regular-expression matching
        idx <- grep(pattern, names(x), ignore.case=ignore.case)
    } else {
        ## sequence matching must be literal (fixed=TRUE) so that e.g. a
        ## DNA pattern is never interpreted as an IUPAC wildcard
        if (ignore.case) {
            subj <- Biostrings::BStringSet(toupper(as.character(x)))
            names(subj) <- names(x)
            pat <- toupper(pattern)
        } else {
            subj <- x
            pat <- pattern
        }
        hit <- Biostrings::vmatchPattern(pat, subj, fixed=TRUE)
        idx <- which(lengths(hit) > 0)
    }
    
    if (length(idx) == 0) {
        message("pattern not found...")
        return(x[0])
    }
    
    x[idx]
}
