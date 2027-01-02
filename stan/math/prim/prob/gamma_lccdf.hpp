#ifndef STAN_MATH_PRIM_PROB_GAMMA_LCCDF_HPP
#define STAN_MATH_PRIM_PROB_GAMMA_LCCDF_HPP

#include <stan/math/prim/meta.hpp>
#include <stan/math/prim/prob/gamma_lcdf.hpp>

namespace stan {
namespace math {

/** \ingroup prob_dists
 * The log complementary cumulative distribution function of the gamma
 * distribution. It is finite where the probability underflows.
 *
 * @tparam T_y type of y
 * @tparam T_shape type of alpha
 * @tparam T_inv_scale type of beta
 * @param y random variable
 * @param alpha shape parameter
 * @param beta inverse scale parameter
 * @return log probability, or sum of log probabilities for containers
 * @throw std::domain_error if alpha or beta is not positive and finite, or y
 * is negative
 * @throw std::invalid_argument if container sizes mismatch
 */
template <typename T_y, typename T_shape, typename T_inv_scale>
inline return_type_t<T_y, T_shape, T_inv_scale> gamma_lccdf(
    const T_y& y, const T_shape& alpha, const T_inv_scale& beta) {
  return internal::gamma_lcdf_impl<true, internal::gamma_arg::product>(
      "gamma_lccdf", "Shape parameter", "Inverse scale parameter", y, alpha,
      beta, 1.0);
}

}  // namespace math
}  // namespace stan

#endif
