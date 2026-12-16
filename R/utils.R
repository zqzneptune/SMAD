## All unordered pairs of the elements of `v`, as a two-column matrix in
## lexicographic index order: (1,2), (1,3), ..., (n-1,n). This order matches
## the column-major order of `lower.tri()`, which HG() and DICE() rely on.
##
## Pairs are generated on integer indices and mapped back to `v`. Passing a
## character vector together with `nThreads` makes RcppAlgos 2.10.x return
## ordered permutations instead of combinations.
.pairs2 <- function(v) {
    if (length(v) < 2L) {
        return(matrix(v[0], ncol = 2L))
    }
    idx <- RcppAlgos::comboGeneral(length(v), 2L)
    matrix(v[idx], ncol = 2L)
}

## Stop unless `datInput` is a data.frame holding all columns in `colInput`.
.checkInput <- function(datInput, colInput) {
    if (!is.data.frame(datInput)) {
        stop("Input data should be data.frame")
    }
    missingCol <- setdiff(colInput, colnames(datInput))
    if (length(missingCol)) {
        stop("Input data missing: ", paste(missingCol, collapse = ", "))
    }
    invisible(TRUE)
}
