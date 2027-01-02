#ifndef STAN_MATH_PRIM_FUN_GRAD_REG_INC_GAMMA_HPP
#define STAN_MATH_PRIM_FUN_GRAD_REG_INC_GAMMA_HPP

#include <stan/math/prim/meta.hpp>
#include <stan/math/prim/err.hpp>
#include <stan/math/prim/fun/constants.hpp>
#include <stan/math/prim/fun/grad_reg_lower_inc_gamma.hpp>
#include <stan/math/prim/fun/is_any_nan.hpp>
#include <stan/math/prim/fun/value_of_rec.hpp>
#include <limits>

namespace stan {
namespace math {

/**
 * Gradient of the regularized upper incomplete gamma function Q(a, z) with
 * respect to the shape parameter a. The ignored arguments keep the signature
 * compatible.
 *
 * @tparam T1 type of the shape parameter
 * @tparam T2 type of the location parameter
 * @param a shape parameter, a > 0
 * @param z location z >= 0
 * @param g ignored, except that NaN gives NaN
 * @param dig ignored, except that NaN gives NaN
 * @param precision ignored
 * @param max_steps ignored
 * @return d/da Q(a, z), or NaN if an argument is NaN
 * @throw std::domain_error if a is not positive and finite, z is negative, or
 * the calculation does not converge (a above 1e14 and z near a)
 */
template <typename T1, typename T2>
inline return_type_t<T1, T2> grad_reg_inc_gamma(T1 a, T2 z, T1 g, T1 dig,
                                                double precision = 1e-6,
                                                int max_steps = 1e5) {
  using TP = return_type_t<T1, T2>;
  if (is_any_nan(a, z, g, dig)) {
    return std::numeric_limits<TP>::quiet_NaN();
  }
  check_positive_finite("grad_reg_inc_gamma", "a", a);
  check_nonnegative("grad_reg_inc_gamma", "z", z);
  if (value_of_rec(z) == INFTY) {
    return 0.0;
  }
  return -grad_reg_lower_inc_gamma(a, z);
}

}  // namespace math
}  // namespace stan
#endif
