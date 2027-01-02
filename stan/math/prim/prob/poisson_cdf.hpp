#ifndef STAN_MATH_PRIM_PROB_POISSON_CDF_HPP
#define STAN_MATH_PRIM_PROB_POISSON_CDF_HPP

#include <stan/math/prim/meta.hpp>
#include <stan/math/prim/fun/exp.hpp>
#include <stan/math/prim/prob/poisson_lcdf.hpp>

namespace stan {
namespace math {

/** \ingroup prob_dists
 * The cumulative distribution function of the Poisson distribution.
 *
 * @tparam T_n type of n
 * @tparam T_rate type of lambda
 * @param n random variable
 * @param lambda rate parameter
 * @return probability, or product of probabilities for containers
 * @throw std::domain_error if lambda is negative
 * @throw std::invalid_argument if container sizes mismatch
 */
template <typename T_n, typename T_rate>
inline return_type_t<T_rate> poisson_cdf(const T_n& n, const T_rate& lambda) {
  return exp(internal::poisson_lcdf_impl<false>("poisson_cdf", n, lambda));
}

}  // namespace math
}  // namespace stan
#endif
