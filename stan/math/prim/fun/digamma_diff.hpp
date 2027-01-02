#ifndef STAN_MATH_PRIM_FUN_DIGAMMA_DIFF_HPP
#define STAN_MATH_PRIM_FUN_DIGAMMA_DIFF_HPP

#include <stan/math/prim/meta.hpp>
#include <stan/math/prim/err.hpp>
#include <stan/math/prim/fun/constants.hpp>
#include <stan/math/prim/fun/digamma.hpp>
#include <stan/math/prim/fun/inv.hpp>
#include <stan/math/prim/fun/is_any_nan.hpp>
#include <stan/math/prim/fun/is_inf.hpp>
#include <stan/math/prim/fun/log1p.hpp>
#include <stan/math/prim/fun/square.hpp>
#include <stan/math/prim/fun/value_of_rec.hpp>
#include <stan/math/prim/functor/apply_scalar_binary.hpp>
#include <array>
#include <cmath>
#include <type_traits>

namespace stan {
namespace math {

/**
 * Return the difference of the digamma function at two arguments that
 * differ by a nonnegative offset,
 *
   \f[
   \mbox{digamma\_diff}(x, d) = \Psi(x + d) - \Psi(x).
   \f]
 *
 * The relative error is a few ulp if the result is in the normal range, also
 * for large `x`, where the two digamma values cancel.
 *
 * @tparam T1 type of the first argument
 * @tparam T2 type of the offset
 * @param x first argument, positive
 * @param d offset, nonnegative
 * @return \f$\Psi(x + d) - \Psi(x)\f$
 * @throw std::domain_error if `x` is not positive or `d` is negative
 */
template <typename T1, typename T2,
          require_all_stan_scalar_t<T1, T2>* = nullptr>
inline return_type_t<T1, T2> digamma_diff(const T1& x, const T2& d) {
  using T_ret = return_type_t<T1, T2>;
  static constexpr const char* function = "digamma_diff";
  if (is_any_nan(x, d)) {
    return NOT_A_NUMBER;
  }
  check_positive(function, "first argument", x);
  check_nonnegative(function, "second argument", d);
  if (is_inf(d)) {
    // NaN if x is infinite too
    return INFTY - value_of_rec(x);
  }

  // For a small count d, a finite sum that is exactly 1 / x at d = 1
  if constexpr (std::is_arithmetic<T2>::value) {
    if (d <= 8 && d == std::floor(d)) {
      T_ret sum(0.0);
      for (int j = static_cast<int>(d) - 1; j >= 0; --j) {
        sum += inv(x + j);
      }
      return sum;
    }
  }
  // The plain difference is at least 0.7 here and does not cancel much
  if (x < 10.0 && d >= 10.0) {
    return digamma(x + d) - digamma(x);
  }

  // Shift x to at least 10, where the asymptotic series is accurate
  T_ret shift_sum(0.0);
  T_ret shifted_x = x;
  while (shifted_x < 10.0) {
    shift_sum += d / (shifted_x + d) / shifted_x;
    shifted_x += 1.0;
  }

  // Coefficients B_{2i} / (2i) of the series in 1 / x^2
  static constexpr std::array<double, 8> coeffs{
      1.0 / 12.0,  -1.0 / 120.0,     1.0 / 252.0, -1.0 / 240.0,
      1.0 / 132.0, -691.0 / 32760.0, 1.0 / 12.0,  -3617.0 / 8160.0};
  const T_ret inv_x = inv(shifted_x);
  const T_ret inv_x_plus_d = inv(shifted_x + d);
  const T_ret inv_diff = d * inv_x_plus_d * inv_x;
  const T_ret inv_x_sq = square(inv_x);
  const T_ret inv_x_plus_d_sq = square(inv_x_plus_d);
  // Horner scheme for the divided difference of the series
  T_ret series = coeffs[7];
  T_ret series_diff = coeffs[7];
  for (int i = 6; i >= 0; --i) {
    series = coeffs[i] + inv_x_plus_d_sq * series;
    series_diff = series + inv_x_sq * series_diff;
  }
  return shift_sum
         + (log1p(d / shifted_x)
            + inv_diff * (0.5 + (inv_x + inv_x_plus_d) * series_diff));
}

/**
 * Enables the vectorized application of the digamma_diff function, when the
 * first and/or second arguments are containers.
 *
 * @tparam T1 type of first input
 * @tparam T2 type of second input
 * @param a First input
 * @param b Second input
 * @return digamma_diff function applied to the two inputs.
 */
template <typename T1, typename T2, require_any_container_t<T1, T2>* = nullptr>
inline auto digamma_diff(T1&& a, T2&& b) {
  return apply_scalar_binary(
      [](auto&& c, auto&& d) {
        return digamma_diff(std::forward<decltype(c)>(c),
                            std::forward<decltype(d)>(d));
      },
      std::forward<T1>(a), std::forward<T2>(b));
}

}  // namespace math
}  // namespace stan

#endif
