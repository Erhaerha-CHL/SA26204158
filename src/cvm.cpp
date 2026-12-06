#include <Rcpp.h>
#include <algorithm>
#include <numeric>
#include <vector>
using namespace Rcpp;

//' @title Permutation test based on the Cramer-von Mises statistic
//' @description Carries out a permutation test for the equality of two
//'   distributions, using the two-sample Cramer-von Mises statistic as the
//'   test statistic. The ranks are computed once and reused for every
//'   permutation, which is where the speed gain over the R version comes from.
//' @param x a numeric vector, the first sample.
//' @param y a numeric vector, the second sample.
//' @param B the number of permutations, a positive integer, 999 by default.
//' @return a list with three elements: \code{statistic}, the observed value of
//'   the test statistic; \code{p.value}, the permutation p-value; and \code{B},
//'   the number of permutations actually used.
//' @details The p-value is computed as (1 + k) / (B + 1), where k is the
//'   number of permuted statistics at least as large as the observed one, so
//'   the p-value never reports zero. Ties are handled with average ranks.
//' @examples
//' \dontrun{
//' set.seed(1)
//' cvmTestC(rnorm(20), rnorm(20, mean = 1))
//' }
//' @export
// [[Rcpp::export]]
List cvmTestC(NumericVector x, NumericVector y, int B = 999) {
  const int n = x.size();
  const int m = y.size();
  const int N = n + m;
  if (n < 2 || m < 2) stop("both samples need at least 2 observations");
  if (B < 1) stop("B must be a positive integer");

  // 合并样本
  std::vector<double> z(N);
  for (int i = 0; i < n; ++i) z[i] = x[i];
  for (int j = 0; j < m; ++j) z[n + j] = y[j];

  // 一次排序求出全部秩，并列取平均秩
  std::vector<int> ord(N);
  std::iota(ord.begin(), ord.end(), 0);
  std::sort(ord.begin(), ord.end(),
            [&](int a, int b) { return z[a] < z[b]; });

  std::vector<double> rk(N);
  for (int i = 0; i < N; ) {
    int j = i;
    while (j + 1 < N && z[ord[j + 1]] == z[ord[i]]) ++j;
    const double avg = 0.5 * (i + j) + 1.0;
    for (int k = i; k <= j; ++k) rk[ord[k]] = avg;
    i = j + 1;
  }

  const double denom = static_cast<double>(n) * m * N;
  const double shift = (4.0 * m * n - 1.0) / (6.0 * N);

  std::vector<double> r(n), s(m);
  std::vector<int> perm(N);
  std::iota(perm.begin(), perm.end(), 0);

  // 给定一个分组排列，算 W^2
  auto stat_of = [&](const std::vector<int> &p) -> double {
    for (int i = 0; i < n; ++i) r[i] = rk[p[i]];
    for (int j = 0; j < m; ++j) s[j] = rk[p[n + j]];
    std::sort(r.begin(), r.end());
    std::sort(s.begin(), s.end());
    double U = 0.0;
    for (int i = 0; i < n; ++i) {
      const double d = r[i] - (i + 1);
      U += n * d * d;
    }
    for (int j = 0; j < m; ++j) {
      const double d = s[j] - (j + 1);
      U += m * d * d;
    }
    return U / denom - shift;
  };

  const double obs = stat_of(perm);   // 原始分组即观测值

  // Fisher-Yates 洗牌 + 重新计算
  int ge = 0;
  for (int b = 0; b < B; ++b) {
    for (int i = N - 1; i > 0; --i) {
      const int j = static_cast<int>(R::runif(0.0, 1.0) * (i + 1));
      std::swap(perm[i], perm[j]);
    }
    if (stat_of(perm) >= obs) ++ge;
  }

  return List::create(Named("statistic") = obs,
                      Named("p.value")   = (1.0 + ge) / (B + 1.0),
                      Named("B")         = B);
}
