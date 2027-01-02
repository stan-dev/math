#ifndef TEST_UNIT_MATH_REV_PROB_INCOMPLETE_GAMMA_CDFS_UTIL_HPP
#define TEST_UNIT_MATH_REV_PROB_INCOMPLETE_GAMMA_CDFS_UTIL_HPP

#include <stan/math/rev.hpp>
#include <gtest/gtest.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <string>
#include <tuple>
#include <vector>

namespace stan {
namespace test {

/** Arguments, value and gradient of a cdf, lcdf or lccdf. */
template <std::size_t N>
struct cdf_reference {
  std::array<double, N> args;
  double value;
  std::array<double, N> grad;
};

/** Relative comparison; references below 1e-300 are compared with 0. */
inline void expect_near_reference(double expected, double actual, double tol) {
  ASSERT_TRUE(std::isfinite(actual));
  const double abs_tol
      = std::fabs(expected) < 1e-300 ? 1e-300 : tol * std::fabs(expected);
  EXPECT_NEAR(expected, actual, abs_tol);
}

/** Compare the value and the reverse mode gradient of f with each row. */
template <typename F, std::size_t N>
inline void expect_cdf_reference(const F& f,
                                 const std::vector<cdf_reference<N>>& rows,
                                 double value_tol = 1e-12) {
  for (std::size_t i = 0; i < rows.size(); ++i) {
    SCOPED_TRACE("row " + std::to_string(i));
    std::array<stan::math::var, N> args;
    std::copy(rows[i].args.begin(), rows[i].args.end(), args.begin());
    stan::math::var result = std::apply(f, args);
    result.grad();
    expect_near_reference(rows[i].value, result.val(), value_tol);
    for (std::size_t k = 0; k < N; ++k) {
      SCOPED_TRACE("argument " + std::to_string(k));
      expect_near_reference(rows[i].grad[k], args[k].adj(), 1e-9);
    }
    stan::math::recover_memory();
  }
}

}  // namespace test
}  // namespace stan

#endif
