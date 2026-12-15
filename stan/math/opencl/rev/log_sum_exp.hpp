#ifndef STAN_MATH_OPENCL_REV_LOG_SUM_EXP_HPP
#define STAN_MATH_OPENCL_REV_LOG_SUM_EXP_HPP
#ifdef STAN_OPENCL

#include <stan/math/opencl/copy.hpp>
#include <stan/math/opencl/prim/log_sum_exp.hpp>
#include <stan/math/opencl/rev/arena_matrix_cl.hpp>
#include <stan/math/opencl/kernel_generator.hpp>
#include <stan/math/prim/fun/constants.hpp>
#include <stan/math/rev/core.hpp>
#include <stan/math/rev/fun/value_of.hpp>
#include <cmath>

namespace stan {
namespace math {

/**
 * Return the log of the sum of the exponentiated values of the specified
 * matrix of values.
 *
 * With \f$m = \max(A)\f$ and \f$\theta = \exp(A - m)\f$, the values
 * \f$\theta\f$ and their sum are computed in one kernel, and \f$\theta\f$
 * is kept for the reverse pass, where the adjoint of `A` is incremented by
 * the softmax \f$\theta / \sum_{n=1}^N \theta_n\f$. Unlike
 * \f$\exp(A - \mbox{log\_sum\_exp}(A))\f$, this does not lose accuracy for
 * inputs with a large range of values.
 *
 * @tparam T type of the vector
 *
 * @param[in] A vector
 * @return the log of the sum of the exponentiated vector values
 */
template <typename T,
          require_all_kernel_expressions_and_none_scalar_t<T>* = nullptr>
inline var log_sum_exp(const var_value<T>& A) {
  if (A.size() == 0) {
    return NEGATIVE_INFTY;
  }
  const double A_max = from_matrix_cl(max_2d(A.val())).maxCoeff();
  arena_matrix_cl<double> theta;
  matrix_cl<double> theta_sum_cl;
  auto theta_expr = exp(A.val() - A_max);
  results(theta, theta_sum_cl) = expressions(theta_expr, sum_2d(theta_expr));
  const double theta_sum = from_matrix_cl(theta_sum_cl).sum();
  const double lse
      = std::isfinite(A_max) ? A_max + std::log(theta_sum) : A_max;

  return make_callback_var(lse, [A, theta, theta_sum](vari& res) mutable {
    A.adj() += res.adj() * elt_divide(theta, theta_sum);
  });
}

}  // namespace math
}  // namespace stan

#endif
#endif
