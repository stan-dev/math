#ifndef STAN_MATH_PRIM_FUN_LOG_GAMMA_TAIL_HPP
#define STAN_MATH_PRIM_FUN_LOG_GAMMA_TAIL_HPP

#include <stan/math/prim/meta.hpp>
#include <stan/math/prim/err/throw_domain_error.hpp>
#include <stan/math/prim/fun/boost_policy.hpp>
#include <stan/math/prim/fun/constants.hpp>
#include <stan/math/prim/fun/digamma.hpp>
#include <stan/math/prim/fun/exp.hpp>
#include <stan/math/prim/fun/expm1.hpp>
#include <stan/math/prim/fun/fabs.hpp>
#include <stan/math/prim/fun/inv.hpp>
#include <stan/math/prim/fun/lgamma_stirling_diff.hpp>
#include <stan/math/prim/fun/log.hpp>
#include <stan/math/prim/fun/log1m.hpp>
#include <stan/math/prim/fun/log1m_exp.hpp>
#include <stan/math/prim/fun/log1p.hpp>
#include <stan/math/prim/fun/value_of.hpp>
#include <stan/math/prim/fun/value_of_rec.hpp>
#include <stan/math/prim/functor/partials_propagator.hpp>
#include <boost/math/special_functions/gamma.hpp>
#include <array>
#include <limits>
#include <type_traits>

namespace stan {
namespace math {
namespace internal {

/**
 * Log of the regularized lower or upper incomplete gamma function, P(a, z) or
 * Q(a, z), with its derivatives. The results are finite where the probability
 * or z underflows. The derivative with respect to log(z) is returned as the log
 * of its absolute value; it is positive for P and negative for Q.
 *
 * @tparam upper true for log Q(a, z), false for log P(a, z)
 * @tparam calc_da true to calculate the derivative with respect to a
 * @tparam calc_dz true to calculate the derivative with respect to log(z)
 * @tparam T_a type of the shape parameter
 * @tparam T_z type of the value parameter
 * @param function name of the calling function for the error message
 * @param a_name name of the argument that sets a for the error message
 * @param a shape parameter, 0 < a < inf
 * @param z value parameter, 0 <= z < inf
 * @param log_z log(z), which is finite if z underflows to 0
 * @return log probability, its derivative with respect to a (0 if not
 * requested), and the log of the absolute derivative with respect to log(z)
 * (not meaningful if not requested)
 * @throw std::domain_error if the continued fraction does not converge, which
 * needs a shape above 1e14
 */
template <bool upper, bool calc_da, bool calc_dz, typename T_a, typename T_z>
inline std::array<return_type_t<T_a, T_z>, 3> log_gamma_tail(
    const char* function, const char* a_name, const T_a& a, const T_z& z,
    const T_z& log_z) {
  static_assert(!std::is_integral_v<T_a> && !std::is_integral_v<T_z>,
                "log_gamma_tail needs real arguments");
  using T_return = return_type_t<T_a, T_z>;
  const double a_val = value_of_rec(a);
  const double z_val = value_of_rec(z);
  // Powers of smaller probabilities underflow in higher order derivatives
  constexpr double min_log_prob = -230;
  // The continued fraction gives Q above this point and P below it
  const bool above = z_val > a_val + 0.5;
  bool use_fraction = calc_da;
  // The value comes from the continued fraction and not from Boost
  bool fraction_value = false;
  T_return log_prob = 0.0;
  if constexpr (is_autodiff_v<T_return>) {
    auto ops_partials = make_partials_propagator(a, log_z);
    const auto tail
        = log_gamma_tail<upper, is_autodiff_v<T_a>, is_autodiff_v<T_z>>(
            function, a_name, value_of(a), value_of(z), value_of(log_z));
    if constexpr (is_autodiff_v<T_a>) {
      partials<0>(ops_partials)[0] = tail[1];
    }
    if constexpr (is_autodiff_v<T_z>) {
      partials<1>(ops_partials)[0] = (upper ? -1.0 : 1.0) * exp(tail[2]);
    }
    log_prob = ops_partials.build(tail[0]);
    use_fraction |= upper == above && value_of_rec(log_prob) < min_log_prob;
  } else {
    // Boost is inaccurate or throws at large shapes
    fraction_value = above || a > 1e8 || z < std::numeric_limits<double>::min();
    if (!fraction_value) {
      const double p = boost::math::gamma_p(a, z, boost_policy_t<>());
      if (p > 0.9) {
        const double q = boost::math::gamma_q(a, z, boost_policy_t<>());
        log_prob = upper ? log(q) : log1m(q);
      } else {
        log_prob = upper ? log1m(p) : log(p);
        fraction_value = !upper && log_prob < min_log_prob;
      }
    }
    use_fraction |= fraction_value;
  }
  const bool fraction_dz = use_fraction && upper == above;

  T_return log_a = 0.0;
  T_return log_z_density = 0.0;
  if (calc_dz || fraction_value) {
    log_a = log(a);
  }
  if ((calc_dz && !fraction_dz) || fraction_value) {
    const T_return z_minus_a = z - a;
    const T_return log_ratio = fabs(z_val - a_val) < 0.5 * a_val
                                   ? T_return(log1p(z_minus_a / a))
                                   : T_return(log_z - log_a);
    log_z_density = a * log_ratio - z_minus_a + 0.5 * log_a - HALF_LOG_TWO_PI
                    - lgamma_stirling_diff(a);
  }

  T_return d_a = 0.0;
  // log(z * density / tail) for the tail of the continued fraction
  T_return log_mills = 0.0;
  if (use_fraction) {
    // Lentz algorithm, Q = z * density / fraction above and
    // P = z * density * (1 + z / fraction) / a below
    const int sign = above ? -1 : 1;
    const T_return first_term = 1.0 + sign * (a - z);
    T_return fraction = first_term;
    T_return inv_upper_ratio = inv(first_term);
    T_return lower_ratio = 0.0;
    T_return d_log_fraction = sign * inv_upper_ratio;
    T_return d_log_upper_ratio = d_log_fraction;
    T_return d_log_lower_ratio = 0.0;
    for (int i = 1;; ++i) {
      if (i > 1000000) {
        throw_domain_error(function, a_name, a_val, "gives the gamma shape ",
                           ", and the continued fraction does not converge");
      }
      const T_return numerator
          = above ? T_return(i * (a - i)) : T_return(i * z);
      const T_return term = first_term + (above ? 2.0 * i : i);
      const T_return upper_ratio = term + numerator * inv_upper_ratio;
      const T_return next_inv_upper_ratio = inv(upper_ratio);
      const T_return next_lower_ratio = inv(term + numerator * lower_ratio);
      const T_return factor = upper_ratio * next_lower_ratio;
      fraction *= factor;
      bool converged = fabs(value_of_rec(factor) - 1.0) < 1e-14;
      if constexpr (calc_da) {
        const double d_numerator = above ? i : 0.0;
        d_log_upper_ratio = (sign
                             + (d_numerator - numerator * d_log_upper_ratio)
                                   * inv_upper_ratio)
                            * next_inv_upper_ratio;
        d_log_lower_ratio
            = -(sign
                + (d_numerator + numerator * d_log_lower_ratio) * lower_ratio)
              * next_lower_ratio;
        const T_return d_log_factor = d_log_upper_ratio + d_log_lower_ratio;
        d_log_fraction += d_log_factor;
        converged &= fabs(value_of_rec(d_log_factor))
                     <= 1e-14 * fabs(value_of_rec(d_log_fraction));
      }
      if (converged) {
        break;
      }
      inv_upper_ratio = next_inv_upper_ratio;
      lower_ratio = next_lower_ratio;
    }
    if (calc_dz || fraction_value) {
      log_mills = above ? T_return(log(fraction)) : log_a - log1p(z / fraction);
    }
    if (fraction_value) {
      const T_return log_tail = log_z_density - log_mills;
      log_prob = upper == above ? log_tail : T_return(log1m_exp(log_tail));
    }
    if constexpr (calc_da) {
      d_a = log_z - digamma(a + 1.0)
            + (above ? inv(a) - d_log_fraction
                     : -d_log_fraction * z / (fraction + z));
      if (upper != above) {
        d_a *= -expm1(-log_prob);
      }
    }
  }
  return {log_prob, d_a,
          fraction_dz ? log_mills : T_return(log_z_density - log_prob)};
}

}  // namespace internal
}  // namespace math
}  // namespace stan

#endif
