#ifndef STAN_MATH_PRIM_PROB_INV_CHI_SQUARE_CDF_HPP
#define STAN_MATH_PRIM_PROB_INV_CHI_SQUARE_CDF_HPP

#include <stan/math/prim/meta.hpp>
#include <stan/math/prim/fun/exp.hpp>
#include <stan/math/prim/prob/gamma_lcdf.hpp>

namespace stan {
namespace math {

/** \ingroup prob_dists
 * The cumulative distribution function of the inverse chi-square distribution.
 *
 * @tparam T_y type of y
 * @tparam T_dof type of nu
 * @param y random variable
 * @param nu degrees of freedom parameter
 * @return probability, or product of probabilities for containers
 * @throw std::domain_error if nu is not positive and finite, or y is negative
 * @throw std::invalid_argument if container sizes mismatch
 */
template <typename T_y, typename T_dof>
inline return_type_t<T_y, T_dof> inv_chi_square_cdf(const T_y& y,
                                                    const T_dof& nu) {
  return exp(internal::gamma_lcdf_impl<true, internal::gamma_arg::quotient>(
      "inv_chi_square_cdf", "Degrees of freedom parameter", "Scale parameter",
      y, nu, 0.5, 0.5));
}

}  // namespace math
}  // namespace stan
#endif
