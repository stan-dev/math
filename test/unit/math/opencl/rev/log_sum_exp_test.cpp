#ifdef STAN_OPENCL
#include <stan/math/opencl/rev.hpp>
#include <stan/math.hpp>
#include <gtest/gtest.h>
#include <test/unit/math/opencl/util.hpp>

auto log_sum_exp_functor
    = [](const auto& a) { return stan::math::log_sum_exp(a); };

TEST(OpenCLLogSumExp, prim_rev_values_small) {
  Eigen::VectorXd a(8);
  a << -2.2, -0.8, 0.5, 1, 1.5, 3, 3.4, 4;
  stan::math::test::compare_cpu_opencl_prim_rev(log_sum_exp_functor, a);
}

TEST(OpenCLLogSumExp, prim_rev_size_0) {
  int N = 0;

  Eigen::MatrixXd a(N, N);
  stan::math::test::compare_cpu_opencl_prim_rev(log_sum_exp_functor, a);
}

TEST(OpenCLLogSumExp, prim_rev_values_large) {
  int N = 71;

  Eigen::MatrixXd a = Eigen::MatrixXd::Random(N, N);
  stan::math::test::compare_cpu_opencl_prim_rev(log_sum_exp_functor, a);
}

TEST(OpenCLLogSumExp, prim_rev_values_large_range) {
  Eigen::VectorXd a(4);
  a << 1e13, 1e13 - 1.0, 1e13 - 2.5, 1e13 - 40.0;
  stan::math::test::compare_cpu_opencl_prim_rev(log_sum_exp_functor, a);
}

TEST(OpenCLLogSumExp, prim_rev_many_small_probabilities) {
  Eigen::VectorXd a = Eigen::VectorXd::Constant(501, -36.0);
  a(0) = 0.0;
  stan::math::test::compare_cpu_opencl_prim_rev(log_sum_exp_functor, a);
}

#endif
