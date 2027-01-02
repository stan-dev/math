#ifndef STAN_MATH_PRIM_PROB_POISSON_LCCDF_HPP
#define STAN_MATH_PRIM_PROB_POISSON_LCCDF_HPP

#include <stan/math/prim/meta.hpp>
#include <stan/math/prim/prob/poisson_lcdf.hpp>

namespace stan {
namespace math {

/** \ingroup prob_dists
 * The log complementary cumulative distribution function of the Poisson
 * distribution. It is finite where the probability underflows.
 *
 * @tparam T_n type of n
 * @tparam T_rate type of lambda
 * @param n random variable
 * @param lambda rate parameter
 * @return log probability, or sum of log probabilities for containers
 * @throw std::domain_error if lambda is negative
 * @throw std::invalid_argument if container sizes mismatch
 */
template <typename T_n, typename T_rate>
inline return_type_t<T_rate> poisson_lccdf(const T_n& n, const T_rate& lambda) {
  return internal::poisson_lcdf_impl<true>("poisson_lccdf", n, lambda);
}

}  // namespace math
}  // namespace stan
#endif
