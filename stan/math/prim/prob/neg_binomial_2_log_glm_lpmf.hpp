#ifndef STAN_MATH_PRIM_PROB_NEG_BINOMIAL_2_LOG_GLM_LPMF_HPP
#define STAN_MATH_PRIM_PROB_NEG_BINOMIAL_2_LOG_GLM_LPMF_HPP

#include <stan/math/prim/meta.hpp>
#include <stan/math/prim/err.hpp>
#include <stan/math/prim/fun/multiply.hpp>
#include <stan/math/prim/fun/as_column_vector_or_scalar.hpp>
#include <stan/math/prim/fun/as_array_or_scalar.hpp>
#include <stan/math/prim/fun/digamma_diff.hpp>
#include <stan/math/prim/fun/dot_product.hpp>
#include <stan/math/prim/fun/lbeta.hpp>
#include <stan/math/prim/fun/log.hpp>
#include <stan/math/prim/fun/log1p.hpp>
#include <stan/math/prim/fun/promote_scalar.hpp>
#include <stan/math/prim/fun/size.hpp>
#include <stan/math/prim/fun/sum.hpp>
#include <stan/math/prim/fun/to_ref.hpp>
#include <stan/math/prim/fun/value_of.hpp>
#include <stan/math/prim/functor/partials_propagator.hpp>
#include <cmath>

namespace stan {
namespace math {

/** \ingroup multivar_dists
 * Returns the log PMF of the Generalized Linear Model (GLM)
 * with Negative-Binomial-2 distribution and log link function.
 * The idea is that neg_binomial_2_log_glm_lpmf(y, x, alpha, beta, phi) should
 * compute a more efficient version of
 * neg_binomial_2_log_lpmf(y, alpha + x * beta, phi) by using analytically
 * simplified gradients.
 * If containers are supplied, returns the log sum of the probabilities.
 *
 * @tparam T_y type of positive int vector of variates (labels);
 * this can also be a single positive integer value;
 * @tparam T_x_scalar type of a scalar in the matrix of independent variables
 * (features)
 * @tparam T_x_rows compile-time number of rows of `x`. It can be either
 * `Eigen::Dynamic` or 1.
 * @tparam T_alpha type of the intercept(s);
 * this can be a vector (of the same length as y) of intercepts or a single
 * value (for models with constant intercept);
 * @tparam T_beta type of the weight vector;
 * this can also be a scalar;
 * @tparam T_precision type of the (positive) precision(s);
 * this can be a vector (of the same length as y, for heteroskedasticity)
 * or a scalar.
 *
 * @param y failures count scalar or vector parameter. If it is a scalar it
 * will be broadcast - used for all instances.
 * @param x design matrix or row vector. If it is a row vector it will be
 * broadcast - used for all instances.
 * @param alpha intercept (in log odds)
 * @param beta weight vector
 * @param phi (vector of) precision parameter(s)
 * @return log probability or log sum of probabilities
 * @throw std::invalid_argument if container sizes mismatch.
 * @throw std::domain_error if x, beta or alpha is infinite.
 * @throw std::domain_error if phi is infinite or non-positive.
 * @throw std::domain_error if y is negative.
 */
template <bool propto, typename T_y, typename T_x, typename T_alpha,
          typename T_beta, typename T_precision,
          require_matrix_t<T_x>* = nullptr>
inline return_type_t<T_x, T_alpha, T_beta, T_precision>
neg_binomial_2_log_glm_lpmf(const T_y& y, const T_x& x, const T_alpha& alpha,
                            const T_beta& beta, const T_precision& phi) {
  using Eigen::Array;
  using Eigen::Dynamic;
  using Eigen::exp;
  using Eigen::log1p;
  using Eigen::Matrix;
  constexpr int T_x_rows = T_x::RowsAtCompileTime;
  using T_partials_return
      = partials_return_t<T_y, T_x, T_alpha, T_beta, T_precision>;
  using T_precision_val = typename std::conditional_t<
      is_vector<T_precision>::value,
      Eigen::Array<partials_return_t<T_precision>, -1, 1>,
      partials_return_t<T_precision>>;
  using T_sum_val = typename std::conditional_t<
      is_vector<T_y>::value || is_vector<T_precision>::value,
      Eigen::Array<partials_return_t<T_y, T_precision>, -1, 1>,
      partials_return_t<T_y, T_precision>>;
  using T_theta_tmp =
      typename std::conditional_t<T_x_rows == 1, T_partials_return,
                                  Array<T_partials_return, Dynamic, 1>>;
  using T_x_ref = ref_type_if_not_constant_t<T_x>;
  using T_alpha_ref = ref_type_if_not_constant_t<T_alpha>;
  using T_beta_ref = ref_type_if_not_constant_t<T_beta>;
  using T_phi_ref = ref_type_if_not_constant_t<T_precision>;

  const size_t N_instances = T_x_rows == 1 ? stan::math::size(y) : x.rows();
  const size_t N_attributes = x.cols();

  static constexpr const char* function = "neg_binomial_2_log_glm_lpmf";
  check_consistent_size(function, "Vector of dependent variables", y,
                        N_instances);
  check_consistent_size(function, "Weight vector", beta, N_attributes);
  check_consistent_size(function, "Vector of precision parameters", phi,
                        N_instances);
  check_consistent_size(function, "Vector of intercepts", alpha, N_instances);
  T_alpha_ref alpha_ref = alpha;
  T_beta_ref beta_ref = beta;
  const auto& beta_val = value_of(beta_ref);
  const auto& alpha_val = value_of(alpha_ref);
  const auto& beta_val_vec = to_ref(as_column_vector_or_scalar(beta_val));
  const auto& alpha_val_vec = to_ref(as_column_vector_or_scalar(alpha_val));
  check_finite(function, "Weight vector", beta_val_vec);
  check_finite(function, "Intercept", alpha_val_vec);

  if (size_zero(y, phi)) {
    return 0;
  }

  const auto& y_ref = to_ref(y);
  T_phi_ref phi_ref = phi;

  const auto& y_val = value_of(y_ref);
  const auto& phi_val = value_of(phi_ref);

  const auto& y_val_vec = to_ref(as_column_vector_or_scalar(y_val));
  const auto& phi_val_vec = to_ref(as_column_vector_or_scalar(phi_val));
  check_nonnegative(function, "Failures variables", y_val_vec);
  check_positive_finite(function, "Precision parameter", phi_val_vec);

  if constexpr (!include_summand<propto, T_x, T_alpha, T_beta,
                                 T_precision>::value) {
    return 0;
  }

  T_x_ref x_ref = x;

  const auto& x_val = to_ref_if<is_autodiff_v<T_beta>>(value_of(x_ref));

  const auto& y_arr = as_array_or_scalar(y_val_vec);
  // The log of an integer array would be truncated
  const auto& phi_arr = promote_scalar<partials_return_t<T_precision>>(
      as_array_or_scalar(phi_val_vec));

  Array<T_partials_return, Dynamic, 1> theta(N_instances);
  if constexpr (T_x_rows == 1) {
    T_theta_tmp theta_tmp = (x_val * beta_val_vec)(0, 0);
    theta = theta_tmp + as_array_or_scalar(alpha_val_vec);
  } else {
    theta = multiply(x_val, beta_val_vec).array();
    theta += as_array_or_scalar(alpha_val_vec);
  }
  check_finite(function, "Matrix of independent variables", theta);
  T_precision_val log_phi = log(phi_arr);
  Array<T_partials_return, Dynamic, 1> theta_minus_log_phi = theta - log_phi;
  Array<T_partials_return, Dynamic, 1> exp_neg_abs_diff
      = (theta_minus_log_phi > 0)
            .select(-theta_minus_log_phi, theta_minus_log_phi)
            .exp();
  Array<T_partials_return, Dynamic, 1> log1p_exp_neg_abs_diff
      = log1p(exp_neg_abs_diff);
  // log1p(mu / phi) with mu = exp(theta)
  Array<T_partials_return, Dynamic, 1> log1p_mu_over_phi
      = (theta_minus_log_phi > 0)
            .select(theta_minus_log_phi + log1p_exp_neg_abs_diff,
                    log1p_exp_neg_abs_diff);

  T_sum_val y_plus_phi = y_arr + phi_arr;

  // Compute the log-density as lchoose(y + phi - 1, y) - y log1p(phi / mu)
  // - phi log1p(mu / phi), which does not cancel for large phi.
  T_partials_return logp
      = -sum(y_arr
                 * (theta_minus_log_phi > 0)
                       .select(log1p_exp_neg_abs_diff,
                               log1p_exp_neg_abs_diff - theta_minus_log_phi)
             + phi_arr * log1p_mu_over_phi);
  if constexpr (include_summand<propto, T_precision>::value) {
    if constexpr (is_vector<T_y>::value || is_vector<T_precision>::value) {
      logp -= sum(lbeta(phi_arr, y_arr + 1.0) + log(y_plus_phi));
    } else {
      logp -= N_instances * (lbeta(phi_arr, y_arr + 1.0) + log(y_plus_phi));
    }
  }
  if constexpr (!include_summand<propto, T_x, T_alpha, T_beta>::value) {
    logp -= sum(y_arr * theta);
  }

  // Compute the necessary derivatives.
  auto ops_partials
      = make_partials_propagator(x_ref, alpha_ref, beta_ref, phi_ref);
  if constexpr (is_any_autodiff_v<T_x, T_beta, T_alpha, T_precision>) {
    // mu / (mu + phi) without mu itself, which overflows for theta > 709
    Array<T_partials_return, Dynamic, 1> mu_over_mu_plus_phi
        = (theta_minus_log_phi > 0).select(1.0, exp_neg_abs_diff)
          / (1.0 + exp_neg_abs_diff);
    if constexpr (is_any_autodiff_v<T_x, T_beta, T_alpha>) {
      Matrix<T_partials_return, Dynamic, 1> theta_derivative
          = y_arr - y_plus_phi * mu_over_mu_plus_phi;
      if constexpr (is_autodiff_v<T_beta>) {
        if constexpr (T_x_rows == 1) {
          edge<2>(ops_partials).partials_ = theta_derivative.sum() * x_val;
        } else if constexpr (T_x::ColsAtCompileTime == 1) {
          edge<2>(ops_partials).partials_[0]
              = dot_product(x_val, theta_derivative);
        } else {
          edge<2>(ops_partials).partials_
              = multiply(x_val.transpose(), theta_derivative);
        }
      }
      if constexpr (is_autodiff_v<T_x>) {
        if constexpr (T_x_rows == 1) {
          edge<0>(ops_partials).partials_
              = beta_val_vec * theta_derivative.sum();
        } else {
          edge<0>(ops_partials).partials_
              = (beta_val_vec * theta_derivative.transpose()).transpose();
        }
      }
      if constexpr (is_autodiff_v<T_alpha>) {
        if constexpr (is_vector<T_alpha>::value) {
          partials<1>(ops_partials) = std::move(theta_derivative);
        } else {
          partials<1>(ops_partials)[0] = sum(theta_derivative);
        }
      }
    }
    if constexpr (is_autodiff_v<T_precision>) {
      Array<T_partials_return, Dynamic, 1> phi_over_mu_plus_phi
          = (theta_minus_log_phi > 0).select(exp_neg_abs_diff, 1.0)
            / (1.0 + exp_neg_abs_diff);
      if constexpr (is_vector<T_precision>::value) {
        edge<3>(ops_partials).partials_
            = mu_over_mu_plus_phi - phi_over_mu_plus_phi * y_arr / phi_arr
              - log1p_mu_over_phi + digamma_diff(phi_arr, y_arr);
      } else {
        partials<3>(ops_partials)[0]
            = sum(mu_over_mu_plus_phi - phi_over_mu_plus_phi * y_arr / phi_arr
                  - log1p_mu_over_phi + digamma_diff(phi_arr, y_arr));
      }
    }
  }
  return ops_partials.build(logp);
}

template <typename T_y, typename T_x, typename T_alpha, typename T_beta,
          typename T_precision>
inline return_type_t<T_x, T_alpha, T_beta, T_precision>
neg_binomial_2_log_glm_lpmf(const T_y& y, const T_x& x, const T_alpha& alpha,
                            const T_beta& beta, const T_precision& phi) {
  return neg_binomial_2_log_glm_lpmf<false>(y, x, alpha, beta, phi);
}
}  // namespace math
}  // namespace stan
#endif
