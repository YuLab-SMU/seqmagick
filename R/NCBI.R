##' download genbank or fasta file by accession number
##'
##'
##' @title download_genbank
##' @param acc accession number(s)
##' @param db supported db, currently 'nuccore'
##' @param format one of 'genbank' or 'fasta'
##' @param outfile output file, by default, acc.gb or acc.fa
##' @return output file vector
##' @export
##' @author Guangchuang Yu
##' @examples
##' \dontrun{
##' tmpgb <- tempfile(fileext = '.gb')
##' tmpfa <- tempfile(fileext = '.fa')
##' download_genbank(acc='AB115403', format='genbank', outfile=tmpgb)
##' download_genbank(acc='AB115403', format='fasta', outfile=tmpfa)
##' }
download_genbank <- function(acc, db="nuccore", format = "genbank", outfile=NULL) {
    if (!is.null(outfile) && (length(outfile) != length(acc))) {
        stop("'outfile' & 'acc' should be equal length...")
    }
    acc <- gsub("\\.\\d+", "", acc)

    ofs <- character(length(acc))
    for (i in seq_along(acc)) {
        if (is.null(outfile)) {
            of <- NULL
        } else {
            of <- outfile[i]
        }
        ofs[i] <- download_genbank_item(acc[i], db, format, of)
    }
    invisible(ofs)
}

##' @importFrom utils download.file
download_genbank_item <- function(acc, db="nuccore", format = "genbank", outfile=NULL) {
    format <- match.arg(format, c('genbank', 'fasta'))
    if (db != "nuccore") {
        stop("currently, only nuccore is supported...")
    }
    url <- paste0("https://www.ncbi.nlm.nih.gov/sviewer/viewer.cgi?tool=portal&sendto=on&log$=seqview&db=",
                  db, '&dopt=', format, '&sort=&val=', acc)

    if (is.null(outfile)) {
        suffix <- '.gb'
        if (format == 'fasta')
            suffix <- '.fa'
        outfile <- paste0(acc, suffix)
    }
    
    .seqmagick_download(url, outfile)
    invisible(outfile)
}

## download to a temporary file first, then move to destfile on success,
## so a failed request never leaves a truncated target behind.
.seqmagick_download <- function(url, destfile) {
    tmp <- tempfile(pattern = "seqmagick-download-", tmpdir = dirname(destfile))
    on.exit(unlink(tmp), add = TRUE)

    status <- utils::download.file(url, destfile = tmp, mode = "wb", quiet = TRUE)
    if (length(status) && !is.na(status) && status != 0) {
        stop(sprintf("failed to download '%s' (download.file status: %s)", url, status),
             call. = FALSE)
    }
    if (!file.exists(tmp) || file.info(tmp)$size == 0) {
        stop(sprintf("download of '%s' returned an empty or missing file", url),
             call. = FALSE)
    }
    first <- readLines(tmp, n = 1L, warn = FALSE)
    if (length(first) && grepl("^\\s*<(!DOCTYPE|html)", first, ignore.case = TRUE)) {
        stop(sprintf("download of '%s' returned an HTML error page", url), call. = FALSE)
    }
    if (!file.rename(tmp, destfile)) {
        stop(sprintf("failed to move downloaded file to '%s'", destfile), call. = FALSE)
    }
    invisible(destfile)
}

##' download fasta sequence by accession number and read as sequence object
##'
##'
##' @title ncbi_fa_read
##' @param acc accession number(s)
##' @param db supported db, currently 'nuccore'
##' @param type one of 'DNA', 'RNA', 'AA', 'unknown' or 'auto'
##' @return BStringSet object
##' @export
##' @author Guangchuang Yu
##' @examples
##' \dontrun{
##' x <- ncbi_fa_read(c('AB115403', 'AB115403.1'))
##' x
##' }
ncbi_fa_read <- function(acc, db="nuccore", type = "auto") {
    if (length(acc) == 0) {
        stop("'acc' is empty...")
    }
    if (anyNA(acc)) {
        stop("'acc' contains NA...")
    }

    if (db != "nuccore") {
        stop("currently, only nuccore is supported...")
    }

    acc <- as.character(acc)
    acc <- gsub("\\.\\d+", "", acc)

    acc_query <- paste0(acc, collapse=",")
    url <- paste0(
        "https://www.ncbi.nlm.nih.gov/sviewer/viewer.cgi?tool=portal&sendto=on&log$=seqview&db=",
        db,
        "&dopt=fasta&sort=&val=",
        acc_query
    )

    f <- tempfile(fileext = ".fasta")
    on.exit(unlink(f), add = TRUE)
    .seqmagick_download(url, f)
    fa_read(f, type=type)
}
