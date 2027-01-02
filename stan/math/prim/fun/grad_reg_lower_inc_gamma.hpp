#ifndef STAN_MATH_PRIM_FUN_LOWER_REG_INC_GAMMA_HPP
#define STAN_MATH_PRIM_FUN_LOWER_REG_INC_GAMMA_HPP

#include <stan/math/prim/meta.hpp>
#include <stan/math/prim/err.hpp>
#include <stan/math/prim/fun/exp.hpp>
#include <stan/math/prim/fun/is_any_nan.hpp>
#include <stan/math/prim/fun/log.hpp>
#include <stan/math/prim/fun/log_gamma_tail.hpp>
#include <limits>

namespace stan {
namespace math {

/**
 * Gradient of the regularized lower incomplete gamma function P(a, z) with
 * respect to the shape parameter a. The ignored arguments keep the signature
 * compatible.
 *
 * @tparam T1 type of a
 * @tparam T2 type of z
 * @param[in] a shape parameter, a > 0
 * @param[in] z value to integrate up to, z >= 0
 * @param[in] precision ignored
 * @param[in] max_steps ignored
 * @return d/da P(a, z), or NaN if an argument is NaN
 * @throw std::domain_error if a is not positive and finite, z is negative or
 * infinite, or the calculation does not converge (a above 1e14 and z near a)
 */
template <typename T1, typename T2>
inline return_type_t<T1, T2> grad_reg_lower_inc_gamma(const T1& a, const T2& z,
                                                      double precision = 1e-10,
                                                      int max_steps = 1e5) {
  using TP = return_type_t<T1, T2>;
  if (is_any_nan(a, z)) {
    return std::numeric_limits<TP>::quiet_NaN();
  }
  check_positive_finite("grad_reg_lower_inc_gamma", "a", a);
  if (z == 0.0) {
    return 0.0;
  }
  check_positive_finite("grad_reg_lower_inc_gamma", "z", z);
  using T_a = promote_args_t<double, T1>;
  using T_z = promote_args_t<double, T2>;
  const auto log_p = internal::log_gamma_tail<false, true, false>(
      "grad_reg_lower_inc_gamma", "a", T_a(a), T_z(z), T_z(log(z)));
  return exp(log_p[0]) * log_p[1];
}

}  // namespace math
}  // namespace stan

#endif
