#ifndef STAN_MATH_OPENCL_REV_LBETA_HPP
#define STAN_MATH_OPENCL_REV_LBETA_HPP
#ifdef STAN_OPENCL

#include <stan/math/opencl/rev/adjoint_results.hpp>
#include <stan/math/prim/meta/is_kernel_expression.hpp>
#include <stan/math/opencl/matrix_cl.hpp>
#include <stan/math/opencl/kernel_generator.hpp>
#include <stan/math/rev/core.hpp>
#include <stan/math/rev/fun/adjoint_of.hpp>
#include <stan/math/rev/fun/value_of.hpp>
#include <stan/math/rev/core/reverse_pass_callback.hpp>
#include <stan/math/prim/fun/value_of.hpp>

namespace stan {
namespace math {

/**
 * Return the elementwise `lbeta()` on two input kernel
 * generator expression
 *
 * @tparam T_a type of first expression
 * @tparam T_b type of second expression
 * @param a first expression
 * @param b second expression
 * @return elementwise `lbeta()`
 */
template <typename T_a, typename T_b,
          require_all_prim_or_rev_kernel_expression_t<T_a, T_b>* = nullptr,
          require_any_var_t<T_a, T_b>* = nullptr,
          require_any_not_stan_scalar_t<T_a, T_b>* = nullptr>
inline auto lbeta(T_a&& a, T_b&& b) {
  arena_t<T_a> a_arena = std::forward<T_a>(a);
  arena_t<T_b> b_arena = std::forward<T_b>(b);

  return make_callback_var(
      lbeta(value_of(a_arena), value_of(b_arena)),
      [a_arena, b_arena](vari_value<matrix_cl<double>>& res) mutable {
        const auto& a_val = value_of(a_arena);
        const auto& b_val = value_of(b_arena);
        auto digamma_ab = digamma(a_val + b_val);
        // Same branch as `internal::lbeta_partial()`, so CPU and device agree
        auto a_deriv = select(a_val < 10.0, digamma(a_val) - digamma_ab,
                              -digamma_diff(a_val, b_val));
        auto b_deriv = select(b_val < 10.0, digamma(b_val) - digamma_ab,
                              -digamma_diff(b_val, a_val));
        adjoint_results(a_arena, b_arena) += expressions(
            elt_multiply(res.adj(), a_deriv), elt_multiply(res.adj(), b_deriv));
      });
}

}  // namespace math
}  // namespace stan

#endif
#endif
