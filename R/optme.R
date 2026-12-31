### =========================================================================
### optimization function for cluster distribution (meta)
### =========================================================================
#' Objective Function for \code{make_blocks()}
#'
#' Internal helper used by \code{make_blocks()} to distribute clusters across
#' folds as evenly as possible.
#'
#' @param x Candidate allocation of the remaining clusters to folds.
#' @param nms Named vector of cluster sizes.
#' @param grps Current fold assignments built before optimization.
#' @param tot Total number of observations across all clusters.
#' @noRd
optme <- function(x, nms, grps, tot) {

  # determine number of observations in each groups from initial step
  grp <- vapply(grps, sum, FUN.VALUE = numeric(1))

  # add the remaining clusters to their suggested groups (a plain loop: this
  # runs for every candidate of the grid search, and stats::aggregate() was
  # ~8x slower; cluster sizes are counts, so the sums are exact)
  x <- as.integer(as.character(x))
  for (k in seq_along(x)) grp[x[k]] <- grp[x[k]] + nms[k]

  # Calculate difference from equal distribution
  sum((grp - tot / length(grp))^2)

}
