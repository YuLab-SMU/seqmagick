##' convert bam file to aligned fasta file
##'
##'
##' @title bam2DNAStringSet
##' @param bamfile bam file
##' @param refseq refseq, DNAStringSet object
##' @return DNAStringSet object
##' @export
##' @author Guangchuang Yu
bam2DNAStringSet <- function(bamfile, refseq) {
    if (length(refseq) > 1) {
        stop("please use bam2DNAStringSet2...")
    }
    .check_bam_packages()
    w <- width(refseq)
    pm <- GenomicRanges::GRanges(names(refseq), IRanges::IRanges(1, w))

    GenomicAlignments::stackStringsFromBam(Rsamtools::BamFile(bamfile),
                                          param=pm,
                                          Lpadding.letter='-',
                                          Rpadding.letter='-',
                                          use.names=TRUE)

}

##' convert bam file to aligned fasta file
##'
##'
##' @title bam2DNAStringSet2
##' @param bamfile bam file
##' @param refseq refseq, DNAStringSet object
##' @return list of DNAStringSet objects
##' @export
##' @author Guangchuang Yu
bam2DNAStringSet2 <- function(bamfile, refseq) {
    .check_bam_packages()
    nms <- names(refseq)
    if (is.null(nms) || anyNA(nms) || any(!nzchar(nms))) {
        nms <- paste0("seq", seq_along(refseq))
    }
    names(refseq) <- nms
    res <- lapply(seq_along(refseq), function(i) {
        bam2DNAStringSet(bamfile, refseq[i])
    })
    setNames(res, nms)
}

.check_bam_packages <- function() {
    for (pkg in c("GenomicAlignments", "GenomicRanges", "IRanges", "Rsamtools")) {
        if (!requireNamespace(pkg, quietly = TRUE)) {
            stop(sprintf("package '%s' is required for bam2DNAStringSet()", pkg),
                 call. = FALSE)
        }
    }
}
