#ifndef TEST_UNIT_MATH_REV_PROB_SKEW_NORMAL_CDF_TEST_HELPERS_HPP
#define TEST_UNIT_MATH_REV_PROB_SKEW_NORMAL_CDF_TEST_HELPERS_HPP

#include <stan/math/rev.hpp>
#include <gtest/gtest.h>
#include <cmath>
#include <vector>

namespace skew_normal_cdf_test {

// The arguments, the log cdf or log ccdf, and its partials, from mpmath.
struct ref_row {
  double y, mu, sigma, alpha;
  double value, d_y, d_mu, d_sigma, d_alpha;
};

inline void expect_relative(double expected, double actual) {
  EXPECT_NEAR(expected, actual, 1e-12 * std::fabs(expected));
}

// Compares f(y, mu, sigma, alpha) with each row, with no or one autodiff
// argument, and the vectorized call over all rows with their sum.
template <typename F>
void expect_rows(const std::vector<ref_row>& rows, const F& f) {
  using stan::math::var;
  for (const auto& row : rows) {
    SCOPED_TRACE(::testing::Message()
                 << "y = " << row.y << ", mu = " << row.mu
                 << ", sigma = " << row.sigma << ", alpha = " << row.alpha);
    expect_relative(row.value, f(row.y, row.mu, row.sigma, row.alpha));
    var y = row.y;
    f(y, row.mu, row.sigma, row.alpha).grad();
    expect_relative(row.d_y, y.adj());
    stan::math::recover_memory();
    var alpha = row.alpha;
    f(row.y, row.mu, row.sigma, alpha).grad();
    expect_relative(row.d_alpha, alpha.adj());
    stan::math::recover_memory();
  }
  std::vector<var> y, mu, sigma, alpha;
  double sum = 0;
  for (const auto& row : rows) {
    y.emplace_back(row.y);
    mu.emplace_back(row.mu);
    sigma.emplace_back(row.sigma);
    alpha.emplace_back(row.alpha);
    sum += row.value;
  }
  var lp = f(y, mu, sigma, alpha);
  lp.grad();
  expect_relative(sum, lp.val());
  for (size_t i = 0; i < rows.size(); ++i) {
    SCOPED_TRACE(::testing::Message() << "row " << i);
    expect_relative(rows[i].d_y, y[i].adj());
    expect_relative(rows[i].d_mu, mu[i].adj());
    expect_relative(rows[i].d_sigma, sigma[i].adj());
    expect_relative(rows[i].d_alpha, alpha[i].adj());
  }
  stan::math::recover_memory();
}

}  // namespace skew_normal_cdf_test

#endif
