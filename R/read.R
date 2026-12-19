##' read sequence alignment file
##'
##' @rdname msa-read
##' @param file multiple sequence file, gzip/bzip2/xz compressed files are supported (.gz/.bz2/.xz)
##' @param type one of 'DNA', 'RNA', 'AA', 'Protein', 'unknown' or 'auto'
##' @return XStringSet object
##' @importFrom Biostrings readBStringSet
##' @importFrom Biostrings readDNAStringSet
##' @importFrom Biostrings readRNAStringSet
##' @importFrom Biostrings readAAStringSet
##' @export
##' @author Guangchuang Yu
##' @examples
##' fa_file <- system.file("extdata/HA.fas", package="seqmagick")
##' fa_read(fa_file)
##'
##' mega_file <- system.file("extdata/mega/Crab_rRNA.meg", package="seqmagick")
##' mega_read(mega_file)
fa_read <- function(file, type = "auto") {
    type <- match.arg(type, c("DNA", "RNA", "AA", "Protein", "unknown", "auto"))
    path <- .plain_text_file(file)
    if (isTRUE(attr(path, "seqmagick_temp"))) {
        on.exit(unlink(as.character(path)), add = TRUE)
    }
    path <- as.character(path)
    if (identical(type, "auto")) type <- guess_sequence_type(path)
    switch(toupper(type),
           DNA     = readDNAStringSet(path),
           RNA     = readRNAStringSet(path),
           AA      = readAAStringSet(path),
           PROTEIN = readAAStringSet(path),
           UNKNOWN = readBStringSet(path))
}

##' read aligned sequences in phylip format
##'
##' Both sequential and interleaved layouts are supported, with compressed
##' input, whitespace tolerance and variable-length (space-containing) names.
##'
##' @title phy_read
##' @param file phylip file
##' @importFrom Biostrings BStringSet
##' @return XStringSet object
##' @export
##' @author Guangchuang Yu
##' @examples
##' phy_file <- system.file("extdata/HA.phy", package="seqmagick")
##' phy_read(phy_file)
phy_read <- function(file) {
    con <- .seq_connection(file, "r")
    on.exit(close(con))
    lines <- readLines(con, warn = FALSE)
    lines <- lines[nzchar(trimws(lines))]
    if (length(lines) < 2L) {
        stop("invalid PHYLIP file: missing header or sequences in '",
             basename(file), "'", call. = FALSE)
    }

    hdr <- strsplit(trimws(lines[1L]), "\\s+")[[1L]]
    if (length(hdr) < 2L) {
        stop("invalid PHYLIP header in '", basename(file), "'", call. = FALSE)
    }
    num <- suppressWarnings(as.numeric(hdr[1L]))
    width <- suppressWarnings(as.numeric(hdr[2L]))
    if (is.na(num) || is.na(width) || num < 1 || width < 1) {
        stop("invalid PHYLIP header in '", basename(file), "'", call. = FALSE)
    }
    num <- as.integer(num)
    width <- as.integer(width)

    data <- sub("\\s+$", "", lines[-1L])
    ndat <- length(data)
    if (ndat < num) {
        stop("incomplete PHYLIP file: expected ", num, " sequences, found ",
             ndat, " in '", basename(file), "'", call. = FALSE)
    }

    if (ndat == num) {
        ## sequential: the last `width` characters are the sequence;
        ## everything before them (spaces included) is the name
        nms <- vapply(data, function(line) {
            start <- nchar(line) - width + 1L
            if (start <= 1L) return("")
            trimws(substring(line, 1L, start - 1L))
        }, character(1L), USE.NAMES = FALSE)
        seqs <- vapply(data, function(line) {
            start <- nchar(line) - width + 1L
            if (start < 1L) return("")
            gsub("\\s+", "", substring(line, start, nchar(line)))
        }, character(1L), USE.NAMES = FALSE)
    } else {
        ## interleaved: the first block carries names, later blocks only
        ## sequences. The sequence start column is taken from block 2.
        block1 <- data[seq_len(num)]
        start <- regexpr("\\S", data[num + 1L])[1L]
        if (start < 1L) start <- 1L
        nms <- vapply(block1, function(line) {
            trimws(substring(line, 1L, start - 1L))
        }, character(1L), USE.NAMES = FALSE)
        seqs <- vapply(block1, function(line) {
            gsub("\\s+", "", substring(line, start, nchar(line)))
        }, character(1L), USE.NAMES = FALSE)
        for (b in seq_len(ceiling(ndat / num))[-1L]) {
            idx <- ((b - 1L) * num + 1L):min(b * num, ndat)
            part <- vapply(data[idx], function(line) {
                gsub("\\s+", "", substring(line, start, nchar(line)))
            }, character(1L), USE.NAMES = FALSE)
            seqs <- paste0(seqs, part)
        }
    }

    names(seqs) <- nms
    .as_xstringset(seqs, "auto")
}

##' extract accession number and sequence from genbank file
##'
##' @title gb_read
##' @param file input genbank file (a vector of files is also accepted)
##' @return sequence object
##' @export
##' @author Guangchuang Yu
gb_read <- function(file) {
    res <- vapply(file, gb_read_item, FUN.VALUE = character(1))
    f <- tempfile(fileext = ".fasta")
    on.exit(unlink(f), add = TRUE)
    cat(res, file = f, sep = "")
    fa_read(f)
}

gb_read_item <- function(file) {
    con <- .seq_connection(file, "r")
    on.exit(close(con))
    x <- readLines(con, warn = FALSE)
    if (!length(x)) {
        stop("empty GenBank file: '", basename(file), "'", call. = FALSE)
    }

    src <- x[grep("^SOURCE", x)]
    if (!length(src)) {
        stop("missing SOURCE line in GenBank file: '", basename(file), "'",
             call. = FALSE)
    }
    acc <- x[grep("^ACCESSION", x)]
    acc_val <- if (length(acc)) sub("^\\S+\\s+(\\S+).*$", "\\1", acc[1L]) else ""
    src_val <- sub("^SOURCE\\s+", "", src[1L])
    header <- if (nzchar(acc_val)) paste0(src_val, "(", acc_val, ")") else src_val

    i <- grep("^ORIGIN", x)
    if (!length(i)) {
        stop("missing ORIGIN line in GenBank file: '", basename(file), "'",
             call. = FALSE)
    }
    end <- grep("^//", x)
    if (!length(end) || end[1L] <= i[1L]) {
        stop("missing '//' terminator in GenBank file: '", basename(file), "'",
             call. = FALSE)
    }
    if (end[1L] == i[1L] + 1L) {
        stop("no sequence found in GenBank file: '", basename(file), "'",
             call. = FALSE)
    }

    ss <- x[(i[1L] + 1L):(end[1L] - 1L)]
    ss <- gsub("\\s+\\d+", "", ss)
    ss <- gsub("\\s+", "", ss)
    ss <- paste0(ss, collapse = "")
    if (!nzchar(ss)) {
        stop("no sequence found in GenBank file: '", basename(file), "'",
             call. = FALSE)
    }
    sprintf(">%s\n%s\n", header, ss)
}

#' @rdname msa-read
#' @export
clw_read <- function(file, type = "auto") {
    con <- .seq_connection(file, "r")
    on.exit(close(con))
    x <- readLines(con, warn = FALSE)
    if (!length(x)) {
        stop("empty CLUSTAL file: '", basename(file), "'", call. = FALSE)
    }
    program <- toupper(sub("^(\\S+)\\s.*", "\\1", x[1L]))
    if (!program %in% c("CLUSTAL", "MUSCLE")) {
        stop("wrong file format: not a CLUSTAL/MUSCLE file ('",
             basename(file), "')", call. = FALSE)
    }
    i <- grep("^\\s+", x, perl = TRUE)
    x <- x[-c(1L, i)]
    x <- x[nzchar(trimws(x))]
    if (!length(x)) {
        stop("no sequence found in CLUSTAL file: '", basename(file), "'",
             call. = FALSE)
    }
    y <- parse_name_seq(x)
    y <- collapse_seqs(y$seqname, y$seqs)
    build_seq_object(y, type)
}

#' @rdname msa-read
#' @export
#' @importFrom stats setNames
sth_read <- function(file, type = "auto") {
    ## STOCKHOLM file: blocks may repeat; keep first-appearance order
    con <- .seq_connection(file, "r")
    on.exit(close(con))
    x <- readLines(con, warn = FALSE)
    if (!length(x) || !grepl("STOCKHOLM", x[1L], fixed = TRUE)) {
        stop("wrong file format: not a STOCKHOLM file ('",
             basename(file), "')", call. = FALSE)
    }

    ## drop annotations (#=GS/#=GF/#=GC/#=GR, ...) and block terminators
    x <- x[!grepl("^\\s*(#|//)", x, perl = TRUE)]
    x <- x[nzchar(trimws(x))]
    if (!length(x)) {
        stop("no sequence found in STOCKHOLM file: '", basename(file), "'",
             call. = FALSE)
    }

    nms <- character()
    seqs <- character()
    for (line in x) {
        parts <- strsplit(trimws(line), "\\s+")[[1L]]
        if (length(parts) < 2L) next
        nm <- parts[1L]
        s <- paste0(parts[-1L], collapse = "")
        if (!nzchar(s)) next
        idx <- match(nm, nms)
        if (is.na(idx)) {
            nms <- c(nms, nm)
            seqs <- c(seqs, s)
        } else {
            seqs[idx] <- paste0(seqs[idx], s)
        }
    }
    if (!length(seqs)) {
        stop("no sequence found in STOCKHOLM file: '", basename(file), "'",
             call. = FALSE)
    }
    names(seqs) <- nms
    .as_xstringset(seqs, type)
}

## normalize a user supplied format name
.normalize_format <- function(format) {
    f <- tolower(format)
    key <- list(fasta = c("fasta", "fa", "fas", "fna", "faa"),
                phylip = c("phylip", "phy"),
                clustal = c("clustal", "clw", "aln"),
                stockholm = c("stockholm", "sth", "sto"),
                mega = c("mega", "meg"),
                genbank = c("genbank", "gb", "gbk"))
    for (nm in names(key)) {
        if (f %in% key[[nm]]) return(nm)
    }
    stop("unsupported sequence format: ", format, call. = FALSE)
}

## extension fallback; compression suffixes are peeled off first
.format_from_ext <- function(file) {
    base <- sub("\\.(gz|bz2|xz)$", "", basename(file), ignore.case = TRUE)
    ext <- tolower(sub("^.*\\.", "", base))
    switch(ext,
           phy = "phylip", phylip = "phylip",
           gb = "genbank", gbk = "genbank", genbank = "genbank",
           clw = "clustal", aln = "clustal", clustal = "clustal",
           sth = "stockholm", sto = "stockholm", stockholm = "stockholm",
           meg = "mega", mega = "mega",
           "fasta")
}

## content first, extension as fallback
.detect_format <- function(file, format = "auto") {
    if (!identical(tolower(format), "auto")) return(.normalize_format(format))
    con <- .seq_connection(file, "r")
    on.exit(close(con))
    head <- readLines(con, n = 50L, warn = FALSE)
    head <- head[nzchar(trimws(head))]
    if (length(head)) {
        first <- toupper(trimws(head[1L]))
        if (startsWith(first, ">")) return("fasta")
        if (grepl("^(CLUSTAL|MUSCLE)\\b", first, perl = TRUE)) return("clustal")
        if (grepl("^#\\s*STOCKHOLM\\b", first, perl = TRUE)) return("stockholm")
        if (grepl("^LOCUS\\b", first, perl = TRUE)) return("genbank")
        if (grepl("^\\d+\\s+\\d+\\b", first, perl = TRUE)) return("phylip")
        if (any(grepl("^#MEGA\\b|^!FORMAT\\b", toupper(trimws(head)), perl = TRUE))) {
            return("mega")
        }
    }
    .format_from_ext(file)
}

##' read a sequence file, detecting its format automatically
##'
##' Format is inferred from file content first, with the extension used as a
##' fallback. MEGA files with several genes are returned as a list.
##'
##' @param file input file (compression is handled transparently)
##' @param format one of 'auto', 'fasta', 'phylip', 'clustal', 'stockholm',
##'        'mega' or 'genbank'
##' @param type sequence type for FASTA/CLUSTAL/STOCKHOLM input
##' @param ... currently unused
##' @return XStringSet (or a list for multi-gene MEGA files)
##' @export
##' @author Guangchuang Yu
##' @examples
##' fa_file <- system.file("extdata/HA.fas", package="seqmagick")
##' seq_read(fa_file)
seq_read <- function(file, format = "auto", type = "auto", ...) {
    fmt <- .detect_format(file, format)
    switch(fmt,
           fasta     = fa_read(file, type = type),
           phylip    = phy_read(file),
           clustal   = clw_read(file, type = type),
           stockholm = sth_read(file, type = type),
           mega      = mega_read(file),
           genbank   = gb_read(file),
           stop("unsupported sequence format: ", format, call. = FALSE))
}
