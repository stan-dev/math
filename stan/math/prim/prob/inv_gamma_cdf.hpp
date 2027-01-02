#ifndef STAN_MATH_PRIM_PROB_INV_GAMMA_CDF_HPP
#define STAN_MATH_PRIM_PROB_INV_GAMMA_CDF_HPP

#include <stan/math/prim/meta.hpp>
#include <stan/math/prim/fun/exp.hpp>
#include <stan/math/prim/prob/gamma_lcdf.hpp>

namespace stan {
namespace math {

/** \ingroup prob_dists
 * The cumulative distribution function of the inverse gamma distribution.
 *
 * @tparam T_y type of y
 * @tparam T_shape type of alpha
 * @tparam T_scale type of beta
 * @param y random variable
 * @param alpha shape parameter
 * @param beta scale parameter
 * @return probability, or product of probabilities for containers
 * @throw std::domain_error if alpha or beta is not positive and finite, or y
 * is negative
 * @throw std::invalid_argument if container sizes mismatch
 */
template <typename T_y, typename T_shape, typename T_scale>
inline return_type_t<T_y, T_shape, T_scale> inv_gamma_cdf(const T_y& y,
                                                          const T_shape& alpha,
                                                          const T_scale& beta) {
  return exp(internal::gamma_lcdf_impl<true, internal::gamma_arg::quotient>(
      "inv_gamma_cdf", "Shape parameter", "Scale parameter", y, alpha, beta,
      1.0));
}

}  // namespace math
}  // namespace stan
#endif
