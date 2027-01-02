#ifndef STAN_MATH_PRIM_PROB_LKJ_CORR_LPDF_HPP
#define STAN_MATH_PRIM_PROB_LKJ_CORR_LPDF_HPP

#include <stan/math/prim/meta.hpp>
#include <stan/math/prim/err.hpp>
#include <stan/math/prim/fun/constants.hpp>
#include <stan/math/prim/fun/lbeta.hpp>
#include <stan/math/prim/fun/lgamma.hpp>
#include <stan/math/prim/fun/log.hpp>
#include <stan/math/prim/fun/sum.hpp>
#include <stan/math/prim/fun/to_ref.hpp>

namespace stan {
namespace math {

template <typename T_shape>
inline return_type_t<double, T_shape> do_lkj_constant(const T_shape& eta,
                                                      const unsigned int& K) {
  // Lewandowski, Kurowicka, and Joe (2009) theorem 5
  const int Km1 = K - 1;
  return_type_t<double, T_shape> constant(-0.25 * K * Km1 * LOG_PI);
  for (int k = 1; k <= Km1; k++) {
    // lgamma(eta + Km1 / 2) - lgamma(eta + (Km1 - k) / 2)
    constant += lgamma(0.5 * k) - lbeta(0.5 * k, eta + 0.5 * (Km1 - k));
  }
  return constant;
}

// LKJ_Corr(y|eta) [ y correlation matrix (not covariance matrix)
//                  eta > 0; eta == 1 <-> uniform]
template <bool propto, typename T_y, typename T_shape>
inline return_type_t<T_y, T_shape> lkj_corr_lpdf(const T_y& y,
                                                 const T_shape& eta) {
  static constexpr const char* function = "lkj_corr_lpdf";

  return_type_t<T_y, T_shape> lp(0.0);
  const auto& y_ref = to_ref(y);
  check_positive(function, "Shape parameter", eta);
  check_corr_matrix(function, "Correlation matrix", y_ref);

  const unsigned int K = y.rows();
  if (K == 0) {
    return 0.0;
  }

  if constexpr (include_summand<propto, T_shape>::value) {
    lp += do_lkj_constant(eta, K);
  }
  if constexpr (is_constant_all<scalar_type<T_shape>>::value) {
    if (eta == 1.0) {
      return lp;
    }
  }

  if constexpr (!include_summand<propto, T_y, T_shape>::value) {
    return lp;
  }

  value_type_t<T_y> sum_values = sum(log(y_ref.ldlt().vectorD()));
  lp += (eta - 1.0) * sum_values;
  return lp;
}

template <typename T_y, typename T_shape>
inline return_type_t<T_y, T_shape> lkj_corr_lpdf(const T_y& y,
                                                 const T_shape& eta) {
  return lkj_corr_lpdf<false>(y, eta);
}

}  // namespace math
}  // namespace stan
#endif
