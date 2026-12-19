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
    type <- toupper(type)
    if (type %in% c("DNA", "RNA")) {
        x <- readBStringSet(path)
        seqs <- .map_invalid_nucleotides(as.character(x), type, "fa_read()")
        names(seqs) <- names(x)
        return(if (type == "DNA") DNAStringSet(seqs) else RNAStringSet(seqs))
    }
    switch(type,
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

    ## Some PHYLIP files (e.g. treeio's sample.phy) carry a tree section
    ## after the sequence matrix ("1" followed by a Newick tree). Try the
    ## one-line-per-sequence layout on the first `num` lines first and
    ## ignore any trailing lines once all sequences are complete.
    first <- data[seq_len(num)]
    seq_extract <- vapply(first, function(line) {
        start <- nchar(line) - width + 1L
        if (start < 1L) return("")
        gsub("\\s+", "", substring(line, start, nchar(line)))
    }, character(1L), USE.NAMES = FALSE)
    name_extract <- vapply(first, function(line) {
        start <- nchar(line) - width + 1L
        if (start <= 1L) return("")
        trimws(substring(line, 1L, start - 1L))
    }, character(1L), USE.NAMES = FALSE)
    is_sequential <- all(nchar(seq_extract) == width) &&
        all(nzchar(name_extract))

    if (is_sequential) {
        ## sequential: the last `width` characters are the sequence;
        ## everything before them (spaces included) is the name
        nms <- name_extract
        seqs <- seq_extract
    } else {
        ## interleaved: the first block carries names, later blocks carry
        ## only sequence chunks. Continuation lines are taken verbatim with
        ## all whitespace stripped, so their indentation is irrelevant; once
        ## every sequence reaches `width`, trailing tree lines are ignored.
        if (ndat <= num) {
            stop("invalid PHYLIP file: cannot parse sequences in '",
                 basename(file), "'", call. = FALSE)
        }
        block1 <- data[seq_len(num)]
        append_blocks <- function(s) {
            for (b in seq_len(ceiling(ndat / num))[-1L]) {
                if (all(nchar(s) == width)) break
                idx <- ((b - 1L) * num + 1L):min(b * num, ndat)
                part <- vapply(data[idx], function(line) {
                    gsub("\\s+", "", line)
                }, character(1L), USE.NAMES = FALSE)
                s <- paste0(s, part)
            }
            s
        }

        ## Preferred parse: a PHYLIP name is the first whitespace-delimited
        ## token; grouping spaces inside the chunk are stripped.
        parts <- strsplit(trimws(block1), "\\s+")
        nms1 <- vapply(parts, function(p) p[1L], character(1L),
                       USE.NAMES = FALSE)
        seqs1 <- vapply(parts, function(p) {
            if (length(p) < 2L) return("")
            paste0(p[-1L], collapse = "")
        }, character(1L), USE.NAMES = FALSE)
        seqs1 <- append_blocks(seqs1)
        valid_chars <- vapply(seqs1, function(s) {
            grepl("^[A-Za-z?*.+\\-]*$", s)
        }, logical(1))

        if (all(nchar(seqs1) == width) && all(valid_chars)) {
            nms <- nms1
            seqs <- seqs1
        } else {
            ## Some real PHYLIP files carry descriptive names containing
            ## spaces. Writers pad those names to a common column, so fall
            ## back to the shared sequence-start column of the first block.
            start <- regexpr("\\S", data[num + 1L])[1L]
            if (start < 1L) start <- 1L
            warning("phy_read(): sequence names appear to contain spaces; ",
                    "falling back to fixed-column parsing of the first block in '",
                    basename(file), "'", call. = FALSE)
            if (start <= 1L) {
                warning("phy_read(): cannot determine the name/sequence boundary: ",
                        "names contain spaces and continuation lines are not indented in '",
                        basename(file), "'", call. = FALSE)
            }
            nms <- vapply(block1, function(line) {
                trimws(substring(line, 1L, start - 1L))
            }, character(1L), USE.NAMES = FALSE)
            if (any(!nzchar(nms))) {
                stop("phy_read(): cannot determine sequence names in '",
                     basename(file), "'; use space-free names or indent continuation lines",
                     call. = FALSE)
            }
            seqs <- vapply(block1, function(line) {
                gsub("\\s+", "", substring(line, start, nchar(line)))
            }, character(1L), USE.NAMES = FALSE)
            seqs <- append_blocks(seqs)
            if (!all(nchar(seqs) == width)) {
                stop("incomplete PHYLIP file: sequence length mismatch in '",
                     basename(file), "'", call. = FALSE)
            }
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
                nexus = c("nexus", "nex", "nxs"),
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
           nex = "nexus", nxs = "nexus", nexus = "nexus",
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
        if (grepl("^#NEXUS\\b", first, perl = TRUE)) return("nexus")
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
##'        'nexus', 'mega' or 'genbank'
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
           nexus     = nexus_read(file, type = type),
           mega      = mega_read(file),
           genbank   = gb_read(file),
           stop("unsupported sequence format: ", format, call. = FALSE))
}
