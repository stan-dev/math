#ifndef STAN_MATH_PRIM_PROB_POISSON_LCDF_HPP
#define STAN_MATH_PRIM_PROB_POISSON_LCDF_HPP

#include <stan/math/prim/meta.hpp>
#include <stan/math/prim/err.hpp>
#include <stan/math/prim/fun/constants.hpp>
#include <stan/math/prim/fun/exp.hpp>
#include <stan/math/prim/fun/log.hpp>
#include <stan/math/prim/fun/log_gamma_tail.hpp>
#include <stan/math/prim/fun/max_size.hpp>
#include <stan/math/prim/fun/scalar_seq_view.hpp>
#include <stan/math/prim/fun/size_zero.hpp>
#include <stan/math/prim/fun/value_of_rec.hpp>
#include <stan/math/prim/functor/partials_propagator.hpp>
#include <limits>

namespace stan {
namespace math {
namespace internal {

/**
 * Shared implementation of the Poisson cdf, lcdf and lccdf. The cdf is the
 * upper tail Q(n + 1, lambda) of the gamma distribution.
 *
 * @tparam ccdf true for the lccdf, false for the lcdf
 * @tparam T_n type of n
 * @tparam T_rate type of lambda
 * @param function name of the calling function for the error messages
 * @param n random variable
 * @param lambda rate parameter
 * @return log probability, or sum of log probabilities for containers
 */
template <bool ccdf, typename T_n, typename T_rate>
inline return_type_t<T_rate> poisson_lcdf_impl(const char* function,
                                               const T_n& n,
                                               const T_rate& lambda) {
  using T_partials_return = partials_return_t<T_n, T_rate>;
  using T_n_ref = ref_type_t<T_n>;
  using T_lambda_ref = ref_type_t<T_rate>;
  check_consistent_sizes(function, "Random variable", n, "Rate parameter",
                         lambda);
  T_n_ref n_ref = n;
  T_lambda_ref lambda_ref = lambda;
  check_nonnegative(function, "Rate parameter", lambda_ref);

  if (size_zero(n, lambda)) {
    return 0;
  }

  auto ops_partials = make_partials_propagator(lambda_ref);
  scalar_seq_view<T_n_ref> n_vec(n_ref);
  scalar_seq_view<T_lambda_ref> lambda_vec(lambda_ref);
  const size_t N = max_size(n, lambda);

  // One element with probability 0 decides the result; gradients are zero
  for (size_t i = 0; i < N; i++) {
    const double lambda_dbl = value_of_rec(lambda_vec.val(i));
    // INT_MAX means an infinite count; for larger rates the result is finite
    const bool infinite_n
        = lambda_dbl < 1e9 && n_vec.val(i) == std::numeric_limits<int>::max();
    if (ccdf ? n_vec.val(i) >= 0 && (lambda_dbl == 0 || infinite_n)
             : n_vec.val(i) < 0 || lambda_dbl == INFTY) {
      return ops_partials.build(negative_infinity());
    }
  }

  T_partials_return log_prob(0.0);
  for (size_t i = 0; i < N; i++) {
    const double lambda_dbl = value_of_rec(lambda_vec.val(i));
    // An element with probability 1 contributes nothing
    if (ccdf && (n_vec.val(i) < 0 || lambda_dbl == INFTY)) {
      continue;
    }
    if (lambda_dbl == 0) {
      if constexpr (is_autodiff_v<T_rate>) {
        partials<0>(ops_partials)[i] -= n_vec.val(i) == 0;
      }
      continue;
    }
    const T_partials_return lambda_val = lambda_vec.val(i);
    const T_partials_return log_lambda = log(lambda_val);
    const auto tail = log_gamma_tail<!ccdf, false, is_autodiff_v<T_rate>>(
        function, "Random variable", n_vec.val(i) + 1.0, lambda_val,
        log_lambda);
    log_prob += tail[0];
    if constexpr (is_autodiff_v<T_rate>) {
      partials<0>(ops_partials)[i]
          += (ccdf ? 1.0 : -1.0) * exp(tail[2] - log_lambda);
    }
  }
  return ops_partials.build(log_prob);
}

}  // namespace internal

/** \ingroup prob_dists
 * The log cumulative distribution function of the Poisson distribution. It is
 * finite where the probability underflows.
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
inline return_type_t<T_rate> poisson_lcdf(const T_n& n, const T_rate& lambda) {
  return internal::poisson_lcdf_impl<false>("poisson_lcdf", n, lambda);
}

}  // namespace math
}  // namespace stan
#endif
