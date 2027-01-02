#ifndef STAN_MATH_PRIM_PROB_SKEW_NORMAL_LCDF_HPP
#define STAN_MATH_PRIM_PROB_SKEW_NORMAL_LCDF_HPP

#include <stan/math/prim/meta.hpp>
#include <stan/math/prim/err.hpp>
#include <stan/math/prim/fun/abs.hpp>
#include <stan/math/prim/fun/constants.hpp>
#include <stan/math/prim/fun/erf.hpp>
#include <stan/math/prim/fun/erfc.hpp>
#include <stan/math/prim/fun/erfcx.hpp>
#include <stan/math/prim/fun/exp.hpp>
#include <stan/math/prim/fun/inv.hpp>
#include <stan/math/prim/fun/log.hpp>
#include <stan/math/prim/fun/log1p.hpp>
#include <stan/math/prim/fun/max_size.hpp>
#include <stan/math/prim/fun/owens_t.hpp>
#include <stan/math/prim/fun/scalar_seq_view.hpp>
#include <stan/math/prim/fun/size_zero.hpp>
#include <stan/math/prim/fun/sqrt.hpp>
#include <stan/math/prim/fun/square.hpp>
#include <stan/math/prim/functor/partials_propagator.hpp>
#include <array>

namespace stan {
namespace math {
namespace internal {

// Nodes and weights of the 32-point Gauss-Laguerre rule, without the 9
// largest nodes, whose weights are below 1e-20.
// clang-format off
inline constexpr std::array<double, 23> skew_normal_gl_nodes = {
    0.04448936583326702, 0.23452610951961853, 0.5768846293018864,
    1.0724487538178176, 1.7224087764446454, 2.5283367064257947,
    3.4922132730219944, 4.616456769749767, 5.903958504174244,
    7.358126733186241, 8.982940924212595, 10.783018632539973,
    12.763697986742725, 14.931139755522556, 17.292454336715316,
    19.855860940336054, 22.630889013196775, 25.628636022459247,
    28.862101816323474, 32.346629153964734, 36.10049480575197,
    40.14571977153944, 44.509207995754934};
inline constexpr std::array<double, 23> skew_normal_gl_weights = {
    0.10921834195238497, 0.21044310793881324, 0.235213229669848,
    0.19590333597288104, 0.12998378628607177, 0.07057862386571744,
    0.03176091250917507, 0.011918214834838558, 0.0037388162946115247,
    0.0009808033066149551, 0.0002148649188013642, 3.920341967987947e-05,
    5.9345416128686326e-06, 7.416404578667552e-07, 7.604567879120781e-08,
    6.350602226625806e-09, 4.281382971040929e-10, 2.3058994918913362e-11,
    9.799379288727094e-13, 3.2378016577292665e-14, 8.171823443420719e-16,
    1.5421338333938235e-17, 2.1197922901636187e-19};
// clang-format on

/**
 * Log of the skew normal cdf, or of its complement if `reflect` is true: if
 * X ~ SkewNormal(mu, sigma, alpha), then -X ~ SkewNormal(-mu, sigma, -alpha).
 *
 * @tparam reflect true for the complement
 * @tparam T_y type of the random variable
 * @tparam T_loc type of the location parameter
 * @tparam T_scale type of the scale parameter
 * @tparam T_shape type of the shape parameter
 * @param function name of the calling function, for error messages
 * @param y random variable
 * @param mu location parameter
 * @param sigma scale parameter
 * @param alpha shape parameter
 * @return The log of the product of the skew normal cdfs.
 */
template <bool reflect, typename T_y, typename T_loc, typename T_scale,
          typename T_shape>
inline return_type_t<T_y, T_loc, T_scale, T_shape> skew_normal_lcdf_impl(
    const char* function, const T_y& y, const T_loc& mu, const T_scale& sigma,
    const T_shape& alpha) {
  using T_partials_return = partials_return_t<T_y, T_loc, T_scale, T_shape>;
  using T_y_ref = ref_type_t<T_y>;
  using T_mu_ref = ref_type_t<T_loc>;
  using T_sigma_ref = ref_type_t<T_scale>;
  using T_alpha_ref = ref_type_t<T_shape>;
  constexpr bool calc_d_z = is_any_autodiff_v<T_y, T_loc, T_scale>;
  constexpr double sign = reflect ? -1.0 : 1.0;
  check_consistent_sizes(function, "Random variable", y, "Location parameter",
                         mu, "Scale parameter", sigma, "Shape parameter",
                         alpha);
  T_y_ref y_ref = y;
  T_mu_ref mu_ref = mu;
  T_sigma_ref sigma_ref = sigma;
  T_alpha_ref alpha_ref = alpha;
  check_not_nan(function, "Random variable", y_ref);
  check_finite(function, "Location parameter", mu_ref);
  check_positive(function, "Scale parameter", sigma_ref);
  check_finite(function, "Shape parameter", alpha_ref);

  if (size_zero(y, mu, sigma, alpha)) {
    return 0;
  }

  auto ops_partials
      = make_partials_propagator(y_ref, mu_ref, sigma_ref, alpha_ref);
  scalar_seq_view<T_y_ref> y_vec(y_ref);
  scalar_seq_view<T_mu_ref> mu_vec(mu_ref);
  scalar_seq_view<T_sigma_ref> sigma_vec(sigma_ref);
  scalar_seq_view<T_alpha_ref> alpha_vec(alpha_ref);
  const size_t N = max_size(y, mu, sigma, alpha);

  T_partials_return cdf_log(0.0);
  for (size_t n = 0; n < N; n++) {
    const T_partials_return sigma_val = sigma_vec.val(n);
    const T_partials_return z
        = sign * (y_vec.val(n) - mu_vec.val(n)) / sigma_val;
    if (z == NEGATIVE_INFTY) {
      cdf_log += NEGATIVE_INFTY;
    } else if (z != INFTY) {
      const T_partials_return alpha_val = sign * alpha_vec.val(n);
      const T_partials_return alpha_z = alpha_val * z;
      const T_partials_return z_sq = square(z);
      const T_partials_return alpha_z_sq = square(alpha_z);
      T_partials_return log_cdf;
      [[maybe_unused]] T_partials_return d_z;
      [[maybe_unused]] T_partials_return d_alpha;
      if (z < 0 && alpha_z <= -2.5) {
        // Phi(z) - 2 T(z, alpha) cancels: integrate the tail by quadrature
        const T_partials_return inv_half_alpha_z_sq = 2.0 / alpha_z_sq;
        const T_partials_return inv_half_sum_sq = 2.0 / (z_sq + alpha_z_sq);
        T_partials_return integral(0.0);
        for (size_t i = 0; i < skew_normal_gl_nodes.size(); ++i) {
          integral
              += skew_normal_gl_weights[i]
                 / ((1.0 + skew_normal_gl_nodes[i] * inv_half_sum_sq)
                    * sqrt(1.0
                           + skew_normal_gl_nodes[i] * inv_half_alpha_z_sq));
        }
        log_cdf = -0.5 * (z_sq + alpha_z_sq)
                  - (LOG_PI + 2.0 * log(-z) + log(alpha_val)
                     + log1p(square(alpha_val)))
                  + log(integral);
        if constexpr (calc_d_z) {
          const T_partials_return neg_mills = SQRT_PI * INV_SQRT_TWO * alpha_z
                                              * erfcx(-alpha_z * INV_SQRT_TWO);
          d_z = z * (1.0 + square(alpha_val)) * neg_mills / integral;
        }
        if constexpr (is_autodiff_v<T_shape>) {
          d_alpha = -z_sq * alpha_val / integral;
        }
      } else {
        if (alpha_val > 1) {
          // Owen's T with the reciprocal shape has less cancellation
          log_cdf = log(2.0 * owens_t(abs(alpha_z), inv(alpha_val))
                        + 0.5 * erfc(-alpha_z * INV_SQRT_TWO)
                              * erf(z * INV_SQRT_TWO));
        } else {
          log_cdf = log(0.5 * erfc(-z * INV_SQRT_TWO)
                        - 2.0 * owens_t(z, alpha_val));
        }
        // on the log scale: the density can underflow where its ratio does not
        if constexpr (calc_d_z) {
          d_z = exp(log(erfc(-alpha_z * INV_SQRT_TWO)) + NEG_LOG_SQRT_TWO_PI
                    - 0.5 * z_sq - log_cdf);
        }
        if constexpr (is_autodiff_v<T_shape>) {
          d_alpha = -exp(-0.5 * (z_sq + alpha_z_sq) - LOG_PI
                         - log1p(square(alpha_val)) - log_cdf);
        }
      }
      cdf_log += log_cdf;
      if constexpr (calc_d_z) {
        const T_partials_return d_z_over_sigma = d_z / sigma_val;
        if constexpr (is_autodiff_v<T_y>) {
          partials<0>(ops_partials)[n] += sign * d_z_over_sigma;
        }
        if constexpr (is_autodiff_v<T_loc>) {
          partials<1>(ops_partials)[n] -= sign * d_z_over_sigma;
        }
        if constexpr (is_autodiff_v<T_scale>) {
          partials<2>(ops_partials)[n] -= d_z_over_sigma * z;
        }
      }
      if constexpr (is_autodiff_v<T_shape>) {
        partials<3>(ops_partials)[n] += sign * d_alpha;
      }
    }
  }
  return ops_partials.build(cdf_log);
}
}  // namespace internal

/** \ingroup prob_dists
 * Returns the log of the skew normal cumulative distribution function.
 *
 * @tparam T_y type of the random variable
 * @tparam T_loc type of the location parameter
 * @tparam T_scale type of the scale parameter
 * @tparam T_shape type of the shape parameter
 * @param y random variable
 * @param mu location parameter
 * @param sigma scale parameter
 * @param alpha shape parameter
 * @return The log of the skew normal cdf evaluated at the specified
 *   arguments. If given containers, the log of the product of the cdfs.
 */
template <typename T_y, typename T_loc, typename T_scale, typename T_shape>
inline return_type_t<T_y, T_loc, T_scale, T_shape> skew_normal_lcdf(
    const T_y& y, const T_loc& mu, const T_scale& sigma, const T_shape& alpha) {
  return internal::skew_normal_lcdf_impl<false>("skew_normal_lcdf", y, mu,
                                                sigma, alpha);
}

}  // namespace math
}  // namespace stan
#endif
