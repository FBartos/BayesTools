// From the package root, compile with -std=c++20 -Iinst/include and run.
#include "BayesTools_cpp20.hpp"
#include <iostream>

int main() {
  int failures = 0;
  auto check = [&](bool ok, const char* name) {
    if (!ok) {
      std::cerr << name << " failed\n";
      ++failures;
    }
  };
  auto close = [](double x, double y) { return std::abs(x - y) < 1e-13; };

  const double logs[] = {-bt::kInf, std::log(2.), std::log(3.)};
  check(close(bt::log_sum_exp(logs), std::log(5.)), "log sum");
  check(close(bt::logaddexp(logs[1], logs[2]), std::log(5.)), "two masses");
  check(bt::log_sum_exp({}) == -bt::kInf &&
        bt::log_sum_exp({logs, 1}) == -bt::kInf, "zero mass");
  for (double odds : {.25, 4.}) {
    const double p = odds / (1. + odds);
    check(close(bt::logistic(std::log(odds)), p), "probability");
    check(close(bt::log_logistic(std::log(odds)), std::log(p)), "log probability");
  }
  check(close(bt::log_logistic(-1000.), -1000.), "log probability in the tail");
  check(close(bt::normal_cdf(-1.), .15865525393145705), "normal lower tail");
  check(close(bt::normal_log_pdf(1.), -1.4189385332046727), "normal log density");

  double cov[] = {4., 2., 2., 10.}, out[4];
  bt::MatConst V(bt_matrix_view_v1{cov, 2, 2, 2});
  bt::MatMut L(bt_matrix_mut_v1{out, 2, 2, 2});
  bt::cholesky_lower(V, false, L);
  check(out[0] == 2 && out[1] == 1 && out[2] == 0 && out[3] == 3, "lower factor");
  cov[3] = 1.;  // Outer product of (2, 1) with itself.
  bt::cholesky_lower(V, true, L);
  check(out[0] == 2 && out[1] == 1 && out[2] == 0 && out[3] == 0, "rank one");
  auto rejected = [&](bool allow_singular) {
    try {
      bt::cholesky_lower(V, allow_singular, L);
    } catch (const bt::Error& e) {
      return e.code == BT_ERR_DOMAIN;
    }
    return false;
  };
  check(rejected(false), "singular covariance without permission");
  cov[0] = 0.;
  check(rejected(true), "nonzero covariance with zero variance");
  return failures != 0;
}
