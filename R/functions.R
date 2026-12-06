# All user-level R functions of the package live in this single file.
# Each exported function needs a roxygen block above it, ending with @export.

#' @title Two-sample Cramer-von Mises statistic
#' @description Computes the two-sample Cramer-von Mises statistic from the
#'   pooled ranks of two samples. Large values indicate that the two samples
#'   are not from the same distribution.
#' @param x a numeric vector, the first sample.
#' @param y a numeric vector, the second sample.
#' @return a single numeric value, the statistic W-squared.
#' @details Let \code{r[1] < ... < r[n]} be the ranks of the \code{x} sample in
#'   the pooled sample, and \code{s[1] < ... < s[m]} the ranks of the \code{y}
#'   sample. Write \code{U} for \code{n} times the sum of \code{(r[i] - i)^2}
#'   plus \code{m} times the sum of \code{(s[j] - j)^2}. The statistic is then
#'   \code{W^2 = U/(n*m*(n+m)) - (4*m*n - 1)/(6*(m+n))}.
#'   Tied observations are handled with average ranks.
#' @examples
#' \dontrun{
#' set.seed(1)
#' cvmStat(rnorm(20), rnorm(20, mean = 1))
#' }
#' @export
cvmStat <- function(x, y) {
  n <- length(x)
  m <- length(y)
  if (n < 2 || m < 2) stop("both samples need at least 2 observations")

  # 合并后求秩，并列取平均秩
  rk <- rank(c(x, y))

  # 两组的秩各自升序排列，再与 1..n、1..m 相减
  r <- sort(rk[seq_len(n)])
  s <- sort(rk[n + seq_len(m)])

  U <- n * sum((r - seq_len(n))^2) + m * sum((s - seq_len(m))^2)
  U / (n * m * (n + m)) - (4 * m * n - 1) / (6 * (m + n))
}
