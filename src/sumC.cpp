#include <Rcpp.h>
using namespace Rcpp;

//' @title Sum a numeric vector in C++
//' @description A C++ implementation of the sum of a numeric vector, used to
//'   demonstrate the Rcpp interface of this package.
//' @param x a numeric vector.
//' @return a single numeric value, the sum of \code{x}.
//' @examples
//' \dontrun{
//' sumC(1:10)
//' }
//' @export
// [[Rcpp::export]]
double sumC(NumericVector x) {
  int n = x.size();
  double total = 0;
  for (int i = 0; i < n; ++i) {
    total += x[i];
  }
  return total;
}
