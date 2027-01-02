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

/** Argument z of P(a, z): beta * y, beta / y or a * beta^2 / y. */
enum class gamma_arg { product, quotient, scaled_quotient };

template <gamma_arg arg, typename T_y, typename T_a, typename T_beta>
inline auto gamma_cdf_arg(const T_y& y, const T_a& a, const T_beta& beta) {
  if constexpr (arg == gamma_arg::product) {
    return beta * y;
  } else if constexpr (arg == gamma_arg::quotient) {
    return beta / y;
  } else {
    return a * (beta / y) * beta;
  }
}

/** Logarithm of gamma_cdf_arg, which is finite where the argument underflows.
 */
template <gamma_arg arg, typename T_y, typename T_a, typename T_beta>
inline auto log_gamma_cdf_arg(const T_y& y, const T_a& a, const T_beta& beta) {
  if constexpr (arg == gamma_arg::product) {
    return log(beta) + log(y);
  } else if constexpr (arg == gamma_arg::quotient) {
    return log(beta) - log(y);
  } else {
    return log(a) + 2.0 * log(beta) - log(y);
  }
}

/**
 * Shared implementation of the cdf, lcdf and lccdf of the gamma, chi-square
 * and inverse gamma families: log P(a, z) or log Q(a, z), a = a_factor * alpha.
 *
 * @tparam upper true for log Q(a, z), false for log P(a, z)
 * @tparam arg form of the argument z
 * @tparam T_y type of y
 * @tparam T_shape type of alpha
 * @tparam T_inv_scale type of beta
 * @param function name of the calling function for the error messages
 * @param alpha_name name of alpha for the error messages
 * @param beta_name name of beta for the error messages
 * @param y random variable
 * @param alpha shape or degrees of freedom parameter
 * @param beta scale or inverse scale parameter
 * @param a_factor factor of alpha in the shape a
 * @return log probability, or sum of log probabilities for containers
 */
template <bool upper, gamma_arg arg, typename T_y, typename T_shape,
          typename T_inv_scale>
inline return_type_t<T_y, T_shape, T_inv_scale> gamma_lcdf_impl(
    const char* function, const char* alpha_name, const char* beta_name,
    const T_y& y, const T_shape& alpha, const T_inv_scale& beta,
    double a_factor) {
  using T_partials_return = partials_return_t<T_y, T_shape, T_inv_scale>;
  using T_y_ref = ref_type_t<T_y>;
  using T_alpha_ref = ref_type_t<T_shape>;
  using T_beta_ref = ref_type_t<T_inv_scale>;
  check_consistent_sizes(function, "Random variable", y, alpha_name, alpha,
                         beta_name, beta);
  T_y_ref y_ref = y;
  T_alpha_ref alpha_ref = alpha;
  T_beta_ref beta_ref = beta;
  check_positive_finite(function, alpha_name, alpha_ref);
  check_positive_finite(function, beta_name, beta_ref);
  check_nonnegative(function, "Random variable", y_ref);

  if (size_zero(y, alpha, beta)) {
    return 0;
  }

  auto ops_partials = make_partials_propagator(y_ref, alpha_ref, beta_ref);

  scalar_seq_view<T_y_ref> y_vec(y_ref);
  scalar_seq_view<T_alpha_ref> alpha_vec(alpha_ref);
  scalar_seq_view<T_beta_ref> beta_vec(beta_ref);
  const size_t N = max_size(y, alpha, beta);

  // z at this y is 0
  constexpr double y_at_zero = arg == gamma_arg::product ? 0.0 : INFTY;
  // One element with probability 0 decides the result; gradients are zero
  for (size_t n = 0; n < N; n++) {
    const double y_dbl = value_of_rec(y_vec.val(n));
    const double z_dbl
        = gamma_cdf_arg<arg>(y_dbl, a_factor * value_of_rec(alpha_vec.val(n)),
                             value_of_rec(beta_vec.val(n)));
    if (upper ? z_dbl == INFTY : y_dbl == y_at_zero) {
      return ops_partials.build(negative_infinity());
    }
  }

  T_partials_return log_prob(0.0);
  for (size_t n = 0; n < N; n++) {
    const double y_dbl = value_of_rec(y_vec.val(n));
    const double z_dbl
        = gamma_cdf_arg<arg>(y_dbl, a_factor * value_of_rec(alpha_vec.val(n)),
                             value_of_rec(beta_vec.val(n)));
    // An element with probability 1 contributes nothing
    if (upper ? y_dbl == y_at_zero : z_dbl == INFTY) {
      continue;
    }
    const partials_return_t<T_y> y_val = y_vec.val(n);
    const partials_return_t<T_shape> alpha_val = alpha_vec.val(n);
    const partials_return_t<T_inv_scale> beta_val = beta_vec.val(n);
    const auto a = a_factor * alpha_val;
    const auto z = gamma_cdf_arg<arg>(y_val, a, beta_val);
    using T_z = std::decay_t<decltype(z)>;
    const T_z log_z = z_dbl < std::numeric_limits<double>::min()
                          ? T_z(log_gamma_cdf_arg<arg>(y_val, a, beta_val))
                          : T_z(log(z));
    constexpr bool scaled = arg == gamma_arg::scaled_quotient;
    constexpr bool calc_dz
        = is_any_autodiff_v<T_y,
                            T_inv_scale> || (scaled && is_autodiff_v<T_shape>);
    const auto tail = log_gamma_tail<upper, is_autodiff_v<T_shape>, calc_dz>(
        function, alpha_name, a, z, log_z);
    log_prob += tail[0];
    constexpr double sign = upper ? -1.0 : 1.0;
    if constexpr (is_autodiff_v<T_y>) {
      constexpr double y_sign = arg == gamma_arg::product ? sign : -sign;
      partials<0>(ops_partials)[n] += y_sign * exp(tail[2] - log(y_val));
    }
    if constexpr (is_autodiff_v<T_shape>) {
      partials<1>(ops_partials)[n] += a_factor * tail[1];
      if constexpr (scaled) {
        partials<1>(ops_partials)[n] += sign * exp(tail[2] - log(alpha_val));
      }
    }
    if constexpr (is_autodiff_v<T_inv_scale>) {
      partials<2>(ops_partials)[n]
          += (scaled ? 2.0 : 1.0) * sign * exp(tail[2] - log(beta_val));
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
  return internal::gamma_lcdf_impl<false, internal::gamma_arg::product>(
      "gamma_lcdf", "Shape parameter", "Inverse scale parameter", y, alpha,
      beta, 1.0);
}

}  // namespace math
}  // namespace stan
#endif
