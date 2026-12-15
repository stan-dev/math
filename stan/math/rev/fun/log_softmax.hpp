#ifndef STAN_MATH_REV_FUN_LOG_SOFTMAX_HPP
#define STAN_MATH_REV_FUN_LOG_SOFTMAX_HPP

#include <stan/math/prim/fun/Eigen.hpp>
#include <stan/math/rev/core.hpp>
#include <stan/math/rev/meta.hpp>
#include <stan/math/prim/meta.hpp>
#include <stan/math/prim/err.hpp>
#include <stan/math/prim/fun/to_ref.hpp>
#include <stan/math/prim/fun/softmax_log_sum_exp.hpp>
#include <stan/math/prim/functor/apply_vector_unary.hpp>

namespace stan {
namespace math {

/**
 * Return the log softmax of the specified vector, row vector, or matrix.
 *
 * @tparam T a `var_value` or Eigen vector, row vector, or matrix with
 *   `var` scalar
 * @param x input
 * @return log softmax of the input, or an empty result if the input is empty
 */
template <typename T, require_rev_matrix_t<T>* = nullptr>
inline auto log_softmax(T&& x) {
  auto x_arena = to_arena(std::forward<T>(x));
  if (x_arena.size() == 0) {
    return x_arena;
  }
  using val_t = plain_type_t<decltype(x_arena.val())>;
  using return_t = return_var_matrix_t<val_t, T>;
  const auto& x_val = to_ref(x_arena.val());
  arena_t<val_t> arena_softmax;
  const double lse = internal::softmax_log_sum_exp(x_val, arena_softmax);
  arena_t<return_t> res = (x_val.array() - lse).matrix();
  reverse_pass_callback([x_arena, res, arena_softmax]() mutable {
    const auto& res_adj = to_ref(res.adj());
    x_arena.adj().array()
        += res_adj.array() - res_adj.sum() * arena_softmax.array();
  });
  return res;
}

/**
 * Return the log softmax of each vector in an array.
 *
 * @tparam T `std::vector` whose scalar type is `var`
 * @param x array of vectors to transform
 * @return array of log softmax results
 */
template <typename T, require_std_vector_st<is_var, T>* = nullptr>
inline auto log_softmax(T&& x) {
  return apply_vector_unary<T>::apply(std::forward<T>(x), [](auto&& v) {
    return log_softmax(std::forward<decltype(v)>(v));
  });
}

}  // namespace math
}  // namespace stan
#endif
