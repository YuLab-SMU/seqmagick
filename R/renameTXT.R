##' rename txt file (eg Description line of fasta file)
##' according to first token (eg accession number)
##'
##'
##' @title renameTXT
##' @param txt_file txt file
##' @param name_file name file
##' @param sep separator
##' @param split logical, split result or not
##' @return None
##' @export
##' @author Guangchuang Yu
renameTXT <- function(txt_file, name_file, sep="_", split=TRUE) {
    txt <- .read_lines_any(txt_file)
    res <- renameTXT_internal(txt, name_file, sep)
    if (split) {
        .write_lines(.insert_suffix(txt_file, "_IN"),  res$name[res$ii])
        .write_lines(.insert_suffix(txt_file, "_OUT"), res$name[res$jj])
    } else {
        .write_lines(.insert_suffix(txt_file, "_rename"), res$name)
    }
}

## append a suffix to the basename only (dots in directory names are left
## untouched, and only the first extension of the basename is shifted)
.insert_suffix <- function(path, suffix) {
    bn <- basename(path)
    bn <- sub("^([^.]+)(\\..+)?$", paste0("\\1", suffix, "\\2"), bn)
    file.path(dirname(path), bn)
}

.write_lines <- function(path, lines) {
    con <- .seq_connection(path, "w")
    on.exit(close(con))
    writeLines(lines, con)
}

renameTXT_internal <- function(txt, name_file, sep="_") {
    acc_txt <- get_first_token(gsub("^>", "", txt), sep)
    
    nm <- unique(.read_lines_any(name_file))
    acc <- get_first_token(gsub("^>", "", nm), sep)
    
    ## pre-allocate instead of repeatedly growing ii/jj with c(ii, i)
    matched <- logical(length(txt))
    for (i in seq_along(txt)) {
        j <- which(acc_txt[i] == acc)
        if (length(j) == 1) {
            matched[i] <- TRUE
            txt[i] <- nm[j]
        } else if (length(j) > 1) {
            matched[i] <- TRUE
            txt[i] <- nm[j[1]]
            warning("multiple match, first record will be used...\n",
                    paste0("\t", nm[j], "\n"))
        }
    }
    list(name=txt, ii=which(matched), jj=which(!matched))
}

get_first_token <- function(x, sep) {
    vapply(x, function(y) {
        z <- unlist(strsplit(y, sep, fixed=TRUE))
        trimws(if (length(z)) z[1] else NA_character_)
    }, character(1))
}
