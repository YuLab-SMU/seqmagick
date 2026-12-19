##' write fasta file
##'
##' @title fa_write
##' @param x XStringSet object
##' @param outfile output file
##' @param layout one of "interleaved" and "sequential"; the recommended way
##'   to control the output layout (preferred over the legacy `type` alias)
##' @param type legacy alias for `layout`, kept for backward compatibility;
##'   supply either `type` or `layout`, not both
##' @return None
##' @export
##' @author Guangchuang Yu
##' @references \url{https://phylipweb.github.io/phylip/}
##' @examples
##' phy_file <- system.file("extdata/HA.phy", package="seqmagick")
##' x <- phy_read(phy_file)
##' fa_file <- tempfile(fileext = '.fas')
##' fa_write(x, fa_file)
fa_write <- function(x, outfile, type = NULL, layout = NULL) {
    layout <- .writer_layout(type, layout, "interleaved", "fa_write")
    x <- .ensure_names(x)
    if (layout == "interleaved") {
        fa_write_interleaved(x, outfile, width = 60L)
    } else {
        fa_write_sequential(x, outfile)
    }
}

##' write phylip file
##'
##' @title phy_write
##' @param x XStringSet object
##' @param outfile output file
##' @param layout one of "interleaved" and "sequential"; the recommended way
##'   to control the output layout (preferred over the legacy `type` alias)
##' @param type legacy alias for `layout`, kept for backward compatibility;
##'   supply either `type` or `layout`, not both
##' @return None
##' @export
##' @author Guangchuang Yu
##' @examples
##' \dontrun{
##' fa_file <- system.file("extdata/HA.fas", package="seqmagick")
##' x <- fa_read(fa_file)
##' aln <- bs_aln(x[1:5])
##' phy_file <- tempfile(fileext = '.phy')
##' phy_write(aln, phy_file)
##' }
phy_write <- function(x, outfile, type = NULL, layout = NULL) {
    layout <- .writer_layout(type, layout, "sequential", "phy_write")
    x <- .ensure_names(x)
    if (layout == "interleaved") {
        phy_write_interleaved(x, outfile)
    } else {
        phy_write_sequential(x, outfile)
    }
}

## Resolve the output layout for fa_write()/phy_write(). `layout` is the
## preferred argument; `type` is a legacy alias kept fully compatible (also
## for positional calls such as fa_write(x, f, "sequential")). Supplying both
## is an error rather than a silent preference.
.writer_layout <- function(type, layout, default, fn) {
    if (!is.null(type) && !is.null(layout)) {
        stop(fn, "(): supply only one of 'type' or 'layout', not both",
             call. = FALSE)
    }
    if (!is.null(layout)) {
        return(match.arg(layout, c("interleaved", "sequential")))
    }
    if (!is.null(type)) {
        return(match.arg(type, c("interleaved", "sequential")))
    }
    default
}

check_alnseq <- function(x) {
    if (length(unique(width(x))) != 1) {
        stop("input fasfile should contains aligned sequences with equal length...")
    }
}

##' @importFrom Biostrings width
##' @importFrom Biostrings toString
phy_write_sequential <- function(x, outfile) {
    check_alnseq(x)

    w <- width(x[1L])
    con <- .seq_connection(outfile, "w")
    on.exit(close(con))
    nms <- names(x)
    name_width <- max(nchar(nms))
    writeLines(paste0(length(x), " ", w), con)
    for (i in seq_along(x)) {
        writeLines(sprintf("%-*s  %s", name_width, nms[i], as.character(x[i])), con)
    }
}

phy_write_interleaved <- function(x, outfile) {
    check_alnseq(x)

    w <- width(x[1L])
    con <- .seq_connection(outfile, "w")
    on.exit(close(con))
    nms <- names(x)
    name_width <- max(nchar(nms))
    pad <- name_width + 2L
    seqs <- as.character(x)
    writeLines(paste0(length(x), " ", w), con)
    nblocks <- ceiling(w / 50L)
    for (b in seq_len(nblocks)) {
        from <- (b - 1L) * 50L + 1L
        to <- min(b * 50L, w)
        for (i in seq_along(x)) {
            chunk <- substring(seqs[i], from, to)
            if (b == 1L) {
                line <- sprintf("%-*s  %s", name_width, nms[i], chunk)
            } else {
                line <- paste0(strrep(" ", pad), chunk)
            }
            writeLines(line, con)
        }
        if (b < nblocks) writeLines("", con)
    }
}

fa_write_interleaved <- function(x, outfile, width = 60L) {
    x <- .ensure_names(x)
    con <- .seq_connection(outfile, "w")
    on.exit(close(con))
    seqs <- as.character(x)
    for (i in seq_along(seqs)) {
        writeLines(paste0(">", names(x)[i]), con)
        n <- nchar(seqs[i])
        if (n <= width) {
            writeLines(seqs[i], con)
        } else {
            from <- seq(1L, n, by = width)
            to <- pmin(from + width - 1L, n)
            writeLines(substring(seqs[i], from, to), con)
        }
    }
}

fa_write_sequential <- function(x, outfile) {
    x <- .ensure_names(x)
    con <- .seq_connection(outfile, "w")
    on.exit(close(con))
    for (i in seq_along(x)) {
        writeLines(paste0(">", names(x)[i]), con)
        writeLines(as.character(x[i]), con)
    }
}

##' write sequences with a single entry point
##'
##' Format defaults to FASTA, except for .phy/.phylip paths (PHYLIP) and
##' .nex/.nxs/.nexus paths (NEXUS). Compressed output (.gz/.bz2/.xz) is
##' written transparently. Sequences without names are given seq1, seq2, ...
##' before writing.
##'
##' @param x XStringSet object
##' @param file output file
##' @param format 'auto', 'fasta', 'phylip' or 'nexus'
##' @param layout 'sequential' (one line per sequence) or 'interleaved'
##' @param width line width for interleaved FASTA/NEXUS output
##' @param ... currently unused
##' @return None (invisibly)
##' @export
##' @author Guangchuang Yu
##' @examples
##' x <- Biostrings::DNAStringSet(c(a="ACGT", b="TTGCA"))
##' f <- tempfile(fileext=".fas")
##' seq_write(x, f)
seq_write <- function(x, file, format = "auto", layout = "sequential", width = 60, ...) {
    layout <- match.arg(layout, c("sequential", "interleaved"))
    x <- .ensure_names(x)
    if (identical(tolower(format), "auto")) {
        fmt <- .format_from_ext(file)
        if (!fmt %in% c("fasta", "phylip", "nexus")) fmt <- "fasta"
    } else {
        fmt <- .normalize_format(format)
        if (!fmt %in% c("fasta", "phylip", "nexus")) {
            stop("seq_write supports only 'fasta', 'phylip' and 'nexus' formats",
                 call. = FALSE)
        }
    }
    if (fmt == "phylip") {
        phy_write(x, file, type = layout)
    } else if (fmt == "nexus") {
        nexus_write(x, file, layout = layout, width = width)
    } else if (layout == "interleaved") {
        fa_write_interleaved(x, file, width = width)
    } else {
        fa_write_sequential(x, file)
    }
    invisible(NULL)
}
