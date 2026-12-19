##' rename fasta sequence name
##'
##'
##' @title fa_rename
##' @param fasfile fasta file
##' @param mapping_file mapping file
##' @param position rename token at specific position
##' @param sep sepator to divide token
##' @param mode one of 'replace', 'prefix' or 'suffix'
##' @param outfile output file
##' @return BStringSet object
##' @importFrom utils read.delim
##' @export
##' @author Guangchuang Yu
fa_rename <- function(fasfile, mapping_file, position=NULL, sep=NULL, mode="replace", outfile) {
    x <- fa_read(fasfile)
    ## keep IDs such as "00123" as character: default type conversion would
    ## turn them into integers and drop the leading zeros
    mapping <- read.delim(mapping_file, header=FALSE,
                          colClasses="character", quote="",
                          stringsAsFactors=FALSE)
    y <- bs_rename(x, mapping, position, sep, mode)
    if (!missing(outfile)) {
        fa_write(y, outfile)
    }
    invisible(y)
}

##' rename sequence
##'
##'
##' @title bs_rename
##' @param x BStringSet object
##' @param mapping two column data.frame
##' @param position rename token at specific position
##' @param sep sepator to divide token
##' @param mode one of 'replace', 'prefix' or 'suffix'
##' @return BStringSet
##' @export
##' @author Guangchuang Yu
bs_rename <- function(x, mapping, position=NULL, sep=NULL, mode="replace") {
    mode <- match.arg(mode, c("replace", "prefix", "suffix"))
    ## defensive: keys/values must be character; match() takes the first hit
    ## so duplicated keys are handled by taking the first record
    mapping[, 1] <- as.character(mapping[, 1])
    mapping[, 2] <- as.character(mapping[, 2])
    
    nn <- names(x)
    
    if (is.null(sep)) {
        id <- nn
    } else {
        id <- vapply(tokenize(nn, sep), function(y) y[1], character(1))
    }
    
    if (!is.null(position)) {
        if (is.null(sep))
            stop("separator should be provided")
        
        tk <- vapply(tokenize(nn, sep), function(y) y[position], character(1))
        
        i <- match(id, mapping[,1])
        
        if (mode == "replace") {
            to <- mapping[i,2]
        } else if (mode == "prefix") {
            to <- paste(mapping[i, 2], tk, sep="")
        } else {
            to <- paste(tk, mapping[i, 2], sep="")
        }
        
        tks <- tokenize(nn, sep)
        tks <- lapply(seq_along(tks), function(k) {
            if (!is.na(position) && position >= 1L && position <= length(tks[[k]])) {
                tks[[k]][position] <- to[k]
            }
            tks[[k]]
        })
        
        id2 <- vapply(tks, paste0, character(1), collapse=sep)
        
    } else {
        i <- match(id, mapping[,1])
        if (mode == "replace") {
            id2 <- mapping[i, 2]
        } else if (mode == "prefix") {
            id2 <- paste(mapping[i,2], id, sep="")
        } else {
            id2 <- paste(id, mapping[i, 2], sep="")
        }
    }
    id2 <- as.character(id2)
    ## unmatched entries may embed 'NA' (with position) or be NA outright
    ii <- is.na(id2) | is.na(i)
    if (any(ii)) {
        message(sum(ii), " sequences failed to rename, original name will be kept...")
        id2[ii] <- nn[ii]
    }
    names(x) <- id2
    return(x)
}

tokenize <- function(x, sep=" ") {
    if (identical(sep, " ")) {
        ## whitespace: collapse runs of spaces/tabs, ignore leading/trailing
        lapply(x, function(y) unlist(strsplit(trimws(y), "\\s+")))
    } else {
        ## any other separator is literal, not a regular expression
        lapply(x, function(y) unlist(strsplit(y, sep, fixed=TRUE)))
    }
}
