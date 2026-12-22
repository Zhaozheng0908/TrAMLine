check_ids <- function(ids) {
  if (!length(ids) || anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids))
    stop("Supply unique, nonempty IDs on both axes.")
}

check_counts <- function(x) {
  if (!is.matrix(x) && !inherits(x,"Matrix")) stop("Expected a matrix.")
  check_ids(rownames(x))
  check_ids(colnames(x))
  v <- if (inherits(x,"sparseMatrix")) Matrix::summary(x)$x else as.vector(x)
  if (!(is.numeric(v) || is.logical(v)) || any(!is.finite(v) | v < 0 |
      v != floor(v) | v > .Machine$integer.max)) stop("Expected nonnegative integer counts.")
}

#' Aggregate one trajectory into equal pseudotime windows
#'
#' @param A Peak-by-cell matrix of fragment counts, dense or sparse.
#' @param B Peak-by-motif binary matrix. Use numeric zeros and ones.
#' @param pseudotime Numeric vector named by cell ID.
#' @param windows Number of equal-width windows, at least two.
#' @return A list with motif-by-window counts, cell assignments and window metadata.
#' @export
aggregate_bnb <- function(A,B,pseudotime,windows) {
  check_counts(A)
  check_counts(B)
  check_ids(names(pseudotime))
  if (!setequal(rownames(A),rownames(B)) || !setequal(colnames(A),names(pseudotime)))
    stop("Peak IDs and cell IDs must match exactly.")
  if (any(B > 1)) stop("B must be binary.")
  if (!is.numeric(pseudotime) || any(!is.finite(pseudotime)) || diff(range(pseudotime)) <= 0)
    stop("Supply finite, varying pseudotimes.")
  if (length(windows)!=1 || !is.finite(windows) || windows<2 ||
      windows>ncol(A) || windows!=floor(windows)) stop("Invalid window count.")
  t <- pseudotime[colnames(A)]
  z <- (t-min(t))/diff(range(t))
  w <- pmin(floor(z*windows)+1,windows)
  n <- tabulate(w,nbins=windows)
  if (any(n==0)) stop("Empty windows. Review coverage or use fewer windows.")
  W <- Matrix::sparseMatrix(i=seq_along(w),j=w,x=1,
        dimnames=list(colnames(A),as.character(seq_len(windows))))
  Y <- as.matrix(Matrix::crossprod(B[rownames(A),,drop=FALSE],A %*% W))
  check_counts(Y)
  j <- seq_len(windows)
  list(counts=Y,cells=data.frame(cell_id=names(t),pseudotime=t,scaled=z,window=w),
       windows=data.frame(window=j,left=(j-1)/windows,right=j/windows,n_cells=n,
                          fragments=as.numeric(Matrix::colSums(A %*% W))))
}

#' Read a simulated single-motif example
#' @return A one-row count matrix with integer window labels.
#' @export
bnb_example <- function() {
  x <- utils::read.csv(system.file("extdata","design_b_sc4_simulated_data.csv",package="TrAMLine"))
  matrix(x$y,1,dimnames=list("simulated",as.character(x$time)))
}
