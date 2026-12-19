##' sequence alignment
##'
##' 
##' @title bs_aln
##' @param x XStringSet object
##' @param method alignment method
##' @param ... additional parameter
##' @return aligned sequences, XStringSet object
##' @importFrom Biostrings DNAStringSet
##' @importFrom Biostrings RNAStringSet
##' @importFrom Biostrings AAStringSet
##' @export
##' @author Guangchuang Yu
##' @examples
##' \dontrun{
##' fa_file <- system.file("extdata/HA.fas", package="seqmagick")
##' x <- fa_read(fa_file)
##' bs_aln(x)
##' }
bs_aln <- function(x, method = 'muscle', ...) {
    method <- match.arg(method, c('muscle'))
    if (!requireNamespace("muscle", quietly = TRUE)) {
        stop("package 'muscle' is required for bs_aln()", call. = FALSE)
    }
    if (method == 'muscle') {
        res <- muscle::muscle(x, ...)
    }

    if (methods::is(res, "DNAStringSet") ||
        methods::is(res, "RNAStringSet") ||
        methods::is(res, "AAStringSet")) {
        return(res)
    }
    if (methods::is(res, "DNAMultipleAlignment")) {
        return(methods::as(res, "DNAStringSet"))
    }
    if (methods::is(res, "RNAMultipleAlignment")) {
        return(methods::as(res, "RNAStringSet"))
    }
    if (methods::is(res, "AAMultipleAlignment")) {
        return(methods::as(res, "AAStringSet"))
    }
    res
}
