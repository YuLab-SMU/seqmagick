##' consensus of aligned sequences
##'
##' 
##' @title consensus
##' @rdname consensus
##' @param x XStringSet or XMultipleAlignment object
##' @param type currently, only DNA supported
##' @return consensus sequence string
##' @export
##' @author Guangchuang Yu
##' @examples
##' \dontrun{
##' fa_file <- system.file("extdata/HA.fas", package="seqmagick")
##' x <- fa_read(fa_file)
##' ## align first 5 sequences, use `bs_aln(x)` to align all sequences
##' aln <- bs_aln(x[1:5])
##' ## or bs_consensus(aln)
##' consensus(aln)
##' }
consensus <- function(x, type="DNA") {
    ## BStringSet() below would erase the alphabet class, so reject protein
    ## input here too instead of silently returning an all-gap consensus.
    if (inherits(x, c("AAStringSet", "AAbin"))) {
        stop("currently only DNA is supported; protein input detected...",
             call. = FALSE)
    }
    bs_consensus(BStringSet(x), type=type)
}

##' consensus of aligned sequences
##'
##' 
##' @title bs_consensus
##' @rdname consensus
##' @param x BStringSet object
##' @param type currently, only DNA supported
##' @param r if any NT > r, it will be selected as representative base
##' @return consensus sequence string
##' @importFrom Biostrings width
##' @importFrom Biostrings consensusMatrix
##' @export
##' @author Guangchuang Yu
bs_consensus <- function(x, type="DNA", r=1) {
    ## consensusMatrix() counts every character it sees, but only A/C/G/T
    ## are meaningful here. Reject protein input explicitly (before width()
    ## can fail on a non-XStringSet class) rather than returning gaps.
    if (inherits(x, c("AAStringSet", "AAbin"))) {
        stop("currently only DNA is supported; protein input detected...",
             call. = FALSE)
    }
    if (length(unique(width(x))) != 1) {
        stop("input sequences were not aligned...")
    }
    
    if (type != "DNA")
        stop("currently only DNA is supported...")
    
    chr <- toupper(as.character(x))
    ## letters that may legitimately appear in a DNA alignment but are not
    ## counted as a base (gaps, IUPAC ambiguity codes, missing data)
    tolerated <- c("A", "C", "G", "T", "N", "R", "Y", "S", "W", "K",
                   "M", "B", "D", "H", "V", "U", "X", "-", "+", ".", "?")
    chars <- unique(unlist(strsplit(chr, "", fixed=TRUE), use.names=FALSE))
    bad <- setdiff(chars, tolerated)
    if (length(bad)) {
        stop("currently only DNA is supported; protein characters found: ",
             paste(sort(bad), collapse=", "), call. = FALSE)
    }
    ## consensusMatrix() keys its rows on the observed characters, so
    ## lowercase input has to be uppercased first; keep the names so the
    ## matrix columns (and therefore the consensus positions) are preserved.
    names(chr) <- names(x)
    x <- BStringSet(chr)
    
    alphabet <- c("A", "C", "G", "T")
    cm <- consensusMatrix(x)
    ## consensusMatrix() only returns rows for characters that actually
    ## occur, and their order is not fixed ("-" may come first). Build a
    ## complete A/C/G/T matrix so no base is ever mistaken for a gap.
    y <- matrix(0, nrow=length(alphabet), ncol=ncol(cm),
                dimnames=list(alphabet, colnames(cm)))
    present <- intersect(alphabet, rownames(cm))
    y[present, ] <- cm[present, , drop=FALSE]
    y[is.na(y)] <- 0
    
    nn <- colSums(y != 0)
    cns <- rep("-", ncol(y))
    
    one <- which(nn == 1)
    if (length(one)) {
        cns[one] <- alphabet[apply(y[, one, drop=FALSE], 2,
                                   function(z) which(z != 0))]
    }
    
    multi <- which(nn > 1)
    if (length(multi)) {
        cns[multi] <- apply(y[, multi, drop=FALSE], 2, function(z) {
            rr <- z / sum(z)
            ii <- if (any(rr > r)) which(rr > r) else which(rr > 0)
            DNA_ambiguity_code(alphabet[ii])
        })
    }
    paste0(cns, collapse='')
}

DNA_ambiguity_code <- function(NT) {
    ## M          A or C
    ## R          A or G
    ## W          A or T
    ## S          C or G
    ## Y          C or T
    ## K          G or T
    ## V        A or C or G
    ## H        A or C or T
    ## D        A or G or T
    ## B        C or G or T
    ## X      G or A or T or C
    ## N      G or A or T or C
    
    NT <- NT |> unique() |>
        toupper() |>
        base::sort()
    
    if (length(NT) < 2) {
        return(NT)
    }
    
    if (length(NT) > 4) {
        stop("length of 'NT' should be ranged between 2 and 4...")
    }
    
    if (length(NT) == 2) {
        if (all(NT == c("A", "C")))
            return("M")
        if (all(NT == c("A", "G")))
            return("R")
        if (all(NT == c("A", "T")))
            return("W")
        if (all(NT == c("C", "G")))
            return("S")
        if (all(NT == c("C", "T")))
            return("Y")
        if (all(NT == c("G", "T")))
            return("K")
    } else if (length(NT) == 3) {
        if (all(NT == c("A", "C", "G")))
            return("V")
        if (all(NT == c("A", "C", "T")))
            return("H")
        if (all(NT == c("A", "G", "T")))
            return("D")
        if (all(NT == c("C", "G", "T")))
            return("B")
    } else {
        if (all(NT == c("A", "C", "G", "T")))
            return("N")
        
    }
    
    stop("wrong alphabet...")
}
