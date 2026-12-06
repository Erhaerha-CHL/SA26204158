# Put all user-level R functions of the package in this single file.
# Every exported function needs a roxygen block above it, ending with @export.
# Functions that are only called internally must have NO roxygen comment.

#' @title Sum a numeric vector in R
#' @description A plain R implementation used as the baseline for timing
#'   comparisons against the C++ version \code{sumC}.
#' @param x a numeric vector.
#' @return a single numeric value, the sum of \code{x}.
#' @examples
#' \dontrun{
#' sumR(1:10)
#' }
#' @export
sumR <- function(x) {
  total <- 0
  for (i in seq_along(x)) total <- total + x[i]
  total
}
