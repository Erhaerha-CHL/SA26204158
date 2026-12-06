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

#' @title Permutation test based on the Cramer-von Mises statistic
#' @description Carries out a permutation test for the equality of two
#'   distributions, using the two-sample Cramer-von Mises statistic. This is the
#'   pure R implementation; \code{\link{cvmTestC}} computes the same test in C++
#'   and runs considerably faster.
#' @param x a numeric vector, the first sample.
#' @param y a numeric vector, the second sample.
#' @param B the number of permutations, a positive integer, 999 by default.
#' @return a list with three elements: \code{statistic}, the observed value of
#'   the test statistic; \code{p.value}, the permutation p-value; and \code{B},
#'   the number of permutations actually used.
#' @details The ranks of the pooled sample are computed once and reused for
#'   every permutation, so the two implementations differ only in the language
#'   of the loop. The p-value is computed as (1 + k) / (B + 1), where k is the
#'   number of permuted statistics at least as large as the observed one, so the
#'   p-value never reports zero. Ties are handled with average ranks, and the
#'   result depends on the random number generator, so call \code{set.seed()}
#'   before the test if it has to be reproduced.
#' @examples
#' \dontrun{
#' set.seed(1)
#' cvmTestR(rnorm(20), rnorm(20, mean = 1), B = 199)
#' }
#' @export
cvmTestR <- function(x, y, B = 999) {
  n <- length(x)
  m <- length(y)
  N <- n + m
  if (n < 2 || m < 2) stop("both samples need at least 2 observations")
  if (B < 1) stop("B must be a positive integer")

  z <- c(x, y)
  rk <- rank(z)   # 秩只算一次，后面每次置换只做取数重排

  # 给定分组下标计算统计量，与 C++ 版逻辑一致
  stat_of <- function(ix) {
    r <- sort(rk[ix[seq_len(n)]])
    s <- sort(rk[ix[n + seq_len(m)]])
    U <- n * sum((r - seq_len(n))^2) + m * sum((s - seq_len(m))^2)
    U / (n * m * N) - (4 * m * n - 1) / (6 * N)
  }

  obs <- stat_of(seq_len(N))

  ge <- 0L
  for (b in seq_len(B)) {
    if (stat_of(sample.int(N)) >= obs) ge <- ge + 1L
  }

  list(statistic = obs, p.value = (1 + ge) / (B + 1), B = B)
}
