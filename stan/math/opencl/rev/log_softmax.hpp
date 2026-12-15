#ifndef STAN_MATH_OPENCL_REV_LOG_SOFTMAX_HPP
#define STAN_MATH_OPENCL_REV_LOG_SOFTMAX_HPP
#ifdef STAN_OPENCL

#include <stan/math/opencl/copy.hpp>
#include <stan/math/opencl/prim/log_softmax.hpp>
#include <stan/math/opencl/prim/sum.hpp>
#include <stan/math/opencl/rev/arena_matrix_cl.hpp>
#include <stan/math/opencl/kernel_generator.hpp>
#include <stan/math/rev/core.hpp>
#include <stan/math/rev/fun/value_of.hpp>
#include <cmath>

namespace stan {
namespace math {

/**
 * Return log of the softmax of the specified vector.
 *
 * With \f$m = \max(A)\f$ and \f$\theta = \exp(A - m)\f$, the values
 * \f$\theta\f$ and their sum are computed in one kernel, and \f$\theta\f$
 * is kept for the reverse pass, which uses the softmax
 * \f$\theta / \sum_{n=1}^N \theta_n\f$. Unlike \f$\exp(\mbox{log\_softmax}(A))\f$,
 * this does not lose accuracy for inputs with a large range of values.
 *
 * @tparam T type of the vector
 *
 * @param[in] A vector
 * @return log of the softmax
 */
template <typename T,
          require_all_kernel_expressions_and_none_scalar_t<T>* = nullptr>
inline var_value<matrix_cl<double>> log_softmax(const var_value<T>& A) {
  if (A.size() == 0) {
    return make_callback_var(log_softmax(A.val()),
                             [](vari_value<matrix_cl<double>>& res) {});
  }
  const double A_max = from_matrix_cl(max_2d(A.val())).maxCoeff();
  arena_matrix_cl<double> theta;
  matrix_cl<double> theta_sum_cl;
  auto theta_expr = exp(A.val() - A_max);
  results(theta, theta_sum_cl) = expressions(theta_expr, sum_2d(theta_expr));
  const double theta_sum = from_matrix_cl(theta_sum_cl).sum();
  const double lse
      = std::isfinite(A_max) ? A_max + std::log(theta_sum) : A_max;

  return make_callback_var(
      matrix_cl<double>(A.val() - lse),
      [A, theta, theta_sum](vari_value<matrix_cl<double>>& res) mutable {
        A.adj() += res.adj() - sum(res.adj()) * elt_divide(theta, theta_sum);
      });
}

}  // namespace math
}  // namespace stan

#endif
#endif
