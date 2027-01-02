#ifndef STAN_MATH_PRIM_PROB_CHI_SQUARE_LCCDF_HPP
#define STAN_MATH_PRIM_PROB_CHI_SQUARE_LCCDF_HPP

#include <stan/math/prim/meta.hpp>
#include <stan/math/prim/prob/gamma_lcdf.hpp>

namespace stan {
namespace math {

/** \ingroup prob_dists
 * The log complementary cumulative distribution function of the chi-square
 * distribution. It is finite where the probability underflows.
 *
 * @tparam T_y type of y
 * @tparam T_dof type of nu
 * @param y random variable
 * @param nu degrees of freedom parameter
 * @return log probability, or sum of log probabilities for containers
 * @throw std::domain_error if nu is not positive and finite, or y is negative
 * @throw std::invalid_argument if container sizes mismatch
 */
template <typename T_y, typename T_dof>
inline return_type_t<T_y, T_dof> chi_square_lccdf(const T_y& y,
                                                  const T_dof& nu) {
  return internal::gamma_lcdf_impl<true, internal::gamma_arg::product>(
      "chi_square_lccdf", "Degrees of freedom parameter",
      "Inverse scale parameter", y, nu, 0.5, 0.5);
}

}  // namespace math
}  // namespace stan
#endif
