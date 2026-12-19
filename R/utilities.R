utils::globalVariables(".")

## detect compression from the extension, falling back to magic bytes
## (gz 1f8b, bz2 'BZh', xz fd377a585a00)
.seq_compression <- function(filename, mode = "r") {
    ext <- tolower(sub("^.*\\.", "", basename(filename)))
    if (ext %in% c("gz", "bz2", "xz")) return(ext)

    if (file.exists(filename) && tolower(mode) %in% c("r", "rb", "rt")) {
        con <- file(filename, open = "rb")
        on.exit(close(con))
        m <- readBin(con, what = "raw", n = 6L)
        if (length(m) >= 2L && all(as.integer(m[1:2]) == c(0x1f, 0x8b))) return("gz")
        if (length(m) >= 3L && all(as.integer(m[1:3]) == c(0x42, 0x5a, 0x68))) return("bz2")
        if (length(m) >= 6L && all(as.integer(m[1:6]) == c(0xfd, 0x37, 0x7a, 0x58, 0x5a, 0x00))) return("xz")
    }
    ""
}

## open a file connection, transparently handling compressed files
.seq_connection <- function(filename, mode = "r") {
    switch(.seq_compression(filename, mode),
           gz  = gzfile(filename, mode),
           bz2 = bzfile(filename, mode),
           xz  = xzfile(filename, mode),
           file(filename, mode))
}

## Biostrings reads gz natively, but needs a plain file for bz2/xz.
## The returned path carries a marker so fa_read can unlink it via on.exit.
.plain_text_file <- function(filename) {
    if (!.seq_compression(filename, "r") %in% c("bz2", "xz")) return(filename)

    con <- .seq_connection(filename, "r")
    on.exit(close(con))
    txt <- tempfile(fileext = ".fa")
    out <- file(txt, "w")
    ok <- FALSE
    on.exit({ close(out); if (!ok) unlink(txt) }, add = TRUE)
    writeLines(readLines(con, warn = FALSE), out)
    ok <- TRUE
    attr(txt, "seqmagick_temp") <- TRUE
    txt
}

## give unnamed sequences stable default names before writing
.ensure_names <- function(x) {
    nms <- names(x)
    bad <- is.null(nms) || anyNA(nms) || any(!nzchar(nms))
    if (bad) {
        if (is.null(nms)) nms <- rep("", length(x))
        fill <- is.na(nms) | !nzchar(nms)
        nms[fill] <- paste0("seq", which(fill))
        names(x) <- nms
    }
    x
}

## read text lines from a (possibly compressed) file
.read_lines_any <- function(path) {
    con <- .seq_connection(path, "r")
    on.exit(close(con))
    readLines(con, warn = FALSE)
}
