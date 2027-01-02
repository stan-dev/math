#ifndef STAN_MATH_OPENCL_PRIM_BETA_BINOMIAL_LPMF_HPP
#define STAN_MATH_OPENCL_PRIM_BETA_BINOMIAL_LPMF_HPP
#ifdef STAN_OPENCL

#include <stan/math/opencl/kernel_generator.hpp>
#include <stan/math/opencl/prim/size.hpp>
#include <stan/math/prim/meta.hpp>
#include <stan/math/prim/err.hpp>
#include <stan/math/prim/fun/binomial_coefficient_log.hpp>
#include <stan/math/prim/fun/constants.hpp>
#include <stan/math/prim/fun/digamma_diff.hpp>
#include <stan/math/prim/fun/lbeta.hpp>
#include <stan/math/prim/fun/lgamma.hpp>
#include <stan/math/prim/fun/lgamma_stirling_diff.hpp>
#include <stan/math/prim/fun/log1p.hpp>
#include <stan/math/prim/fun/log_rising_factorial_ratio.hpp>
#include <stan/math/prim/fun/max_size.hpp>
#include <stan/math/prim/functor/partials_propagator.hpp>
#include <stan/math/prim/fun/elt_multiply.hpp>
#include <stan/math/prim/fun/elt_divide.hpp>

namespace stan {
namespace math {

namespace internal {
/** \ingroup opencl
 * Return the kernel generator expression of
 * `internal::log_rising_factorial_ratio()` for x >= 10. The expression refers
 * to the arguments, so they must outlive it.
 *
 * @tparam T_x type of the argument of the first rising factorial
 * @tparam T_b type of the shift of the second rising factorial
 * @tparam T_k type of the number of factors
 * @param x argument of the first rising factorial, at least 10
 * @param b shift of the second rising factorial, positive
 * @param k number of factors, nonnegative and not necessarily an integer
 * @return expression for log((x)_k / (x + b)_k)
 */
template <typename T_x, typename T_b, typename T_k>
inline auto log_rising_factorial_ratio_cl(const T_x& x, const T_b& b,
                                          const T_k& k) {
  return elt_multiply(x - 0.5, log1p(elt_multiply(elt_divide(k, x),
                                                  elt_divide(b, x + b + k))))
         - elt_multiply(k, log1p(elt_divide(b, x + k)))
         - elt_multiply(b, log1p(elt_divide(k, x + b)))
         + lgamma_stirling_diff(x + k) - lgamma_stirling_diff(x)
         + lgamma_stirling_diff(x + b) - lgamma_stirling_diff(x + b + k);
}
}  // namespace internal

/** \ingroup opencl
 * Returns the log PMF of the Beta-Binomial distribution with given population
 * size, prior success, and prior failure parameters. Given containers of
 * matching sizes, returns the log sum of probabilities.
 *
 * @tparam T_n type of success parameter
 * @tparam T_N type of population size parameter
 * @tparam T_size1 type of prior success parameter
 * @tparam T_size2 type of prior failure parameter
 * @param n success parameter
 * @param N population size parameter
 * @param alpha prior success parameter
 * @param beta prior failure parameter
 * @return log probability or log sum of probabilities
 * @throw std::domain_error if N, alpha, or beta fails to be positive
 * @throw std::invalid_argument if container sizes mismatch
 */
template <
    bool propto, typename T_n_cl, typename T_N_cl, typename T_size1_cl,
    typename T_size2_cl,
    require_all_prim_or_rev_kernel_expression_t<T_n_cl, T_size1_cl,
                                                T_size2_cl>* = nullptr,
    require_any_not_stan_scalar_t<T_n_cl, T_size1_cl, T_size2_cl>* = nullptr>
inline return_type_t<T_n_cl, T_size1_cl, T_size2_cl> beta_binomial_lpmf(
    const T_n_cl& n, const T_N_cl N, const T_size1_cl& alpha,
    const T_size2_cl& beta) {
  using std::isfinite;
  static constexpr const char* function = "beta_binomial_lpmf(OpenCL)";

  check_consistent_sizes(function, "Successes variable", n,
                         "Population size parameter", N,
                         "First prior sample size parameter", alpha,
                         "Second prior sample size parameter", beta);
  const size_t N_size = max_size(n, N, alpha, beta);
  if (N_size == 0) {
    return 0.0;
  }
  if constexpr (!include_summand<propto, T_size1_cl, T_size2_cl>::value) {
    return 0.0;
  }

  const auto& alpha_col = as_column_vector_or_scalar(alpha);
  const auto& beta_col = as_column_vector_or_scalar(beta);

  const auto& alpha_val = value_of(alpha_col);
  const auto& beta_val = value_of(beta_col);

  // The expressions below evaluate functions of scalar shapes on the host
  if constexpr (is_stan_scalar<T_size1_cl>::value) {
    check_positive_finite(function, "First prior sample size parameter",
                          alpha_val);
  }
  if constexpr (is_stan_scalar<T_size2_cl>::value) {
    check_positive_finite(function, "Second prior sample size parameter",
                          beta_val);
  }

  auto check_N_nonnegative
      = check_cl(function, "Population size parameter", N, "nonnegative");
  auto N_nonnegative = N >= 0;
  auto check_alpha_pos_finite
      = check_cl(function, "First prior sample size parameter", alpha_val,
                 "positive finite");
  auto alpha_pos_finite = alpha_val > 0.0 && isfinite(alpha_val);
  auto check_beta_pos_finite
      = check_cl(function, "Second prior sample size parameter", beta_val,
                 "positive finite");
  auto beta_pos_finite = beta_val > 0.0 && isfinite(beta_val);

  auto return_neg_inf = (n < 0 || n > N) + constant(0, N_size, 1);
  auto failures = N - n;
  auto alpha_plus_n = alpha_val + n;
  // The difference of the two lbeta values cancels for large shapes
  auto lbeta_diff = select(
      alpha_val < internal::lbeta_difference_max_shape
          || beta_val < internal::lbeta_difference_max_shape,
      lbeta(alpha_plus_n, failures + beta_val) - lbeta(alpha_val, beta_val),
      internal::log_rising_factorial_ratio_cl(alpha_val, beta_val, n)
          + internal::log_rising_factorial_ratio_cl(beta_val, alpha_plus_n,
                                                    failures));
  auto logp_expr = colwise_sum(static_select<include_summand<propto>::value>(
      binomial_coefficient_log(N, n) + lbeta_diff, lbeta_diff));

  auto digamma_diff_total = digamma_diff(alpha_val + beta_val, N);
  auto alpha_deriv = digamma_diff(alpha_val, n) - digamma_diff_total;
  auto beta_deriv = digamma_diff(beta_val, failures) - digamma_diff_total;

  matrix_cl<double> logp_cl;
  matrix_cl<int> return_neg_inf_cl;
  matrix_cl<double> alpha_deriv_cl;
  matrix_cl<double> beta_deriv_cl;

  results(check_N_nonnegative, check_alpha_pos_finite, check_beta_pos_finite,
          logp_cl, return_neg_inf_cl, alpha_deriv_cl, beta_deriv_cl)
      = expressions(N_nonnegative, alpha_pos_finite, beta_pos_finite, logp_expr,
                    return_neg_inf,
                    calc_if<is_autodiff_v<T_size1_cl>>(alpha_deriv),
                    calc_if<is_autodiff_v<T_size2_cl>>(beta_deriv));

  if (from_matrix_cl(return_neg_inf_cl).any()) {
    return LOG_ZERO;
  }

  double logp = sum(from_matrix_cl(logp_cl));

  auto ops_partials = make_partials_propagator(alpha_col, beta_col);
  if constexpr (is_autodiff_v<T_size1_cl>) {
    partials<0>(ops_partials) = std::move(alpha_deriv_cl);
  }
  if constexpr (is_autodiff_v<T_size2_cl>) {
    partials<1>(ops_partials) = std::move(beta_deriv_cl);
  }

  return ops_partials.build(logp);
}

}  // namespace math
}  // namespace stan
#endif
#endif
