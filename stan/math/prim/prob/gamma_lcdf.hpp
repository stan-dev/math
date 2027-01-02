#ifndef STAN_MATH_PRIM_PROB_GAMMA_LCDF_HPP
#define STAN_MATH_PRIM_PROB_GAMMA_LCDF_HPP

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
#include <type_traits>

namespace stan {
namespace math {
namespace internal {

/**
 * Shared implementation of the gamma cdf, lcdf and lccdf.
 *
 * @tparam upper true for the lccdf, false for the lcdf
 * @tparam T_y type of y
 * @tparam T_shape type of alpha
 * @tparam T_inv_scale type of beta
 * @param function name of the calling function for the error messages
 * @param y random variable
 * @param alpha shape parameter
 * @param beta inverse scale parameter
 * @return log probability, or sum of log probabilities for containers
 */
template <bool upper, typename T_y, typename T_shape, typename T_inv_scale>
inline return_type_t<T_y, T_shape, T_inv_scale> gamma_lcdf_impl(
    const char* function, const T_y& y, const T_shape& alpha,
    const T_inv_scale& beta) {
  using T_partials_return = partials_return_t<T_y, T_shape, T_inv_scale>;
  using T_y_ref = ref_type_t<T_y>;
  using T_alpha_ref = ref_type_t<T_shape>;
  using T_beta_ref = ref_type_t<T_inv_scale>;
  check_consistent_sizes(function, "Random variable", y, "Shape parameter",
                         alpha, "Inverse scale parameter", beta);
  T_y_ref y_ref = y;
  T_alpha_ref alpha_ref = alpha;
  T_beta_ref beta_ref = beta;
  check_positive_finite(function, "Shape parameter", alpha_ref);
  check_positive_finite(function, "Inverse scale parameter", beta_ref);
  check_nonnegative(function, "Random variable", y_ref);

  if (size_zero(y, alpha, beta)) {
    return 0;
  }

  auto ops_partials = make_partials_propagator(y_ref, alpha_ref, beta_ref);

  scalar_seq_view<T_y_ref> y_vec(y_ref);
  scalar_seq_view<T_alpha_ref> alpha_vec(alpha_ref);
  scalar_seq_view<T_beta_ref> beta_vec(beta_ref);
  const size_t N = max_size(y, alpha, beta);

  // One element with probability 0 decides the result; gradients are zero
  for (size_t n = 0; n < N; n++) {
    const double y_dbl = value_of_rec(y_vec.val(n));
    if (upper ? value_of_rec(beta_vec.val(n)) * y_dbl == INFTY : y_dbl == 0) {
      return ops_partials.build(negative_infinity());
    }
  }

  T_partials_return log_prob(0.0);
  for (size_t n = 0; n < N; n++) {
    const double y_dbl = value_of_rec(y_vec.val(n));
    const double beta_y_dbl = value_of_rec(beta_vec.val(n)) * y_dbl;
    // An element with probability 1 contributes nothing
    if (upper ? y_dbl == 0 : beta_y_dbl == INFTY) {
      continue;
    }
    const partials_return_t<T_y> y_val = y_vec.val(n);
    const partials_return_t<T_shape> alpha_val = alpha_vec.val(n);
    const partials_return_t<T_inv_scale> beta_val = beta_vec.val(n);
    const auto beta_y = beta_val * y_val;
    using T_beta_y = std::decay_t<decltype(beta_y)>;
    const T_beta_y log_beta_y = beta_y_dbl < std::numeric_limits<double>::min()
                                    ? T_beta_y(log(beta_val) + log(y_val))
                                    : T_beta_y(log(beta_y));
    const auto tail = log_gamma_tail<upper, is_autodiff_v<T_shape>,
                                     is_any_autodiff_v<T_y, T_inv_scale>>(
        function, "Shape parameter", alpha_val, beta_y, log_beta_y);
    log_prob += tail[0];
    constexpr double sign = upper ? -1.0 : 1.0;
    if constexpr (is_autodiff_v<T_y>) {
      partials<0>(ops_partials)[n] += sign * exp(tail[2] - log(y_val));
    }
    if constexpr (is_autodiff_v<T_shape>) {
      partials<1>(ops_partials)[n] += tail[1];
    }
    if constexpr (is_autodiff_v<T_inv_scale>) {
      partials<2>(ops_partials)[n] += sign * exp(tail[2] - log(beta_val));
    }
  }
  return ops_partials.build(log_prob);
}

}  // namespace internal

/** \ingroup prob_dists
 * The log cumulative distribution function of the gamma distribution. It is
 * finite where the probability underflows.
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
inline return_type_t<T_y, T_shape, T_inv_scale> gamma_lcdf(
    const T_y& y, const T_shape& alpha, const T_inv_scale& beta) {
  return internal::gamma_lcdf_impl<false>("gamma_lcdf", y, alpha, beta);
}

}  // namespace math
}  // namespace stan
#endif
