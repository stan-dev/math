#ifndef STAN_MATH_PRIM_FUN_LOG_RISING_FACTORIAL_RATIO_HPP
#define STAN_MATH_PRIM_FUN_LOG_RISING_FACTORIAL_RATIO_HPP

#include <stan/math/prim/meta.hpp>
#include <stan/math/prim/fun/lbeta.hpp>
#include <stan/math/prim/fun/lgamma_stirling_diff.hpp>
#include <stan/math/prim/fun/log1p.hpp>

namespace stan {
namespace math {
namespace internal {

// Below this shape a difference of two lbeta values is accurate and faster
inline constexpr double lbeta_difference_max_shape = 1e3;

/**
 * Return the log of the ratio of two rising factorials,
 * lgamma(x + k) - lgamma(x) - lgamma(x + b + k) + lgamma(x + b).
 * For x >= 10 the lgamma values are replaced by their Stirling form, in which
 * the large terms cancel analytically.
 *
 * @tparam T type of the arguments
 * @param x argument of the first rising factorial, positive
 * @param b shift of the second rising factorial, positive
 * @param k number of factors, nonnegative and not necessarily an integer
 * @return log((x)_k / (x + b)_k)
 */
template <typename T>
inline T log_rising_factorial_ratio(const T& x, const T& b, const T& k) {
  if (k == 0) {
    return T(0.0);
  }
  if (x < lgamma_stirling_diff_useful) {
    return lbeta(k, T(x + b)) - lbeta(k, x);
  }
  const T x_plus_b = x + b;
  const T x_plus_k = x + k;
  const T total = x_plus_b + k;
  return (x - 0.5) * log1p(k / x * (b / total)) - k * log1p(b / x_plus_k)
         - b * log1p(k / x_plus_b) + lgamma_stirling_diff(x_plus_k)
         - lgamma_stirling_diff(x) + lgamma_stirling_diff(x_plus_b)
         - lgamma_stirling_diff(total);
}

}  // namespace internal
}  // namespace math
}  // namespace stan

#endif
