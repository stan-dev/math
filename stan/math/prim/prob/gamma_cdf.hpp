#ifndef STAN_MATH_PRIM_PROB_GAMMA_CDF_HPP
#define STAN_MATH_PRIM_PROB_GAMMA_CDF_HPP

#include <stan/math/prim/meta.hpp>
#include <stan/math/prim/fun/exp.hpp>
#include <stan/math/prim/prob/gamma_lcdf.hpp>

namespace stan {
namespace math {

/** \ingroup prob_dists
 * The cumulative distribution function of the gamma distribution.
 *
 * @tparam T_y type of y
 * @tparam T_shape type of alpha
 * @tparam T_inv_scale type of beta
 * @param y random variable
 * @param alpha shape parameter
 * @param beta inverse scale parameter
 * @return probability, or product of probabilities for containers
 * @throw std::domain_error if alpha or beta is not positive and finite, or y
 * is negative
 * @throw std::invalid_argument if container sizes mismatch
 */
template <typename T_y, typename T_shape, typename T_inv_scale>
inline return_type_t<T_y, T_shape, T_inv_scale> gamma_cdf(
    const T_y& y, const T_shape& alpha, const T_inv_scale& beta) {
  return exp(internal::gamma_lcdf_impl<false, internal::gamma_arg::product>(
      "gamma_cdf", "Shape parameter", "Inverse scale parameter", y, alpha, beta,
      1.0));
}

}  // namespace math
}  // namespace stan
#endif
