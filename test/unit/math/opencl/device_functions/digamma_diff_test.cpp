#ifdef STAN_OPENCL
#include <stan/math.hpp>
#include <stan/math/opencl/kernels/device_functions/digamma.hpp>
#include <stan/math/opencl/kernels/device_functions/digamma_diff.hpp>
#include <stan/math/opencl/kernel_cl.hpp>
#include <test/unit/math/prim/fun/digamma_diff_reference.hpp>
#include <gtest/gtest.h>
#include <cmath>
#include <limits>
#include <string>

static const std::string test_digamma_diff_kernel_code
    = STRINGIFY(__kernel void test(__global double *C, __global double *A,
                                   __global double *B) {
        const int i = get_global_id(0);
        C[i] = digamma_diff(A[i], B[i]);
      });

const stan::math::opencl_kernels::kernel_cl<
    stan::math::opencl_kernels::out_buffer,
    stan::math::opencl_kernels::in_buffer,
    stan::math::opencl_kernels::in_buffer>
    digamma_diff_kernel(
        "test", {stan::math::opencl_kernels::digamma_device_function,
                 stan::math::opencl_kernels::digamma_diff_device_function,
                 test_digamma_diff_kernel_code});

namespace {
Eigen::VectorXd digamma_diff_cl(const Eigen::VectorXd &x,
                                const Eigen::VectorXd &d) {
  stan::math::matrix_cl<double> x_cl(x);
  stan::math::matrix_cl<double> d_cl(d);
  stan::math::matrix_cl<double> res_cl(x.size(), 1);
  digamma_diff_kernel(cl::NDRange(x.size()), res_cl, x_cl, d_cl);
  return stan::math::from_matrix_cl<Eigen::VectorXd>(res_cl);
}
}  // namespace

TEST(MathMatrixCL, digamma_diff_matches_cpu) {
  // log-uniform x in [1e-3, 1e16] and d in [1e-3, 1e8]
  const int n = 4096;
  Eigen::VectorXd x
      = ((Eigen::ArrayXd::Random(n) * 9.5 + 6.5) * std::log(10.0)).exp();
  Eigen::VectorXd d
      = ((Eigen::ArrayXd::Random(n) * 5.5 + 2.5) * std::log(10.0)).exp();
  Eigen::VectorXd res = digamma_diff_cl(x, d);
  Eigen::VectorXd cpu = stan::math::digamma_diff(x, d);
  for (int i = 0; i < n; ++i) {
    EXPECT_NEAR(res(i), cpu(i), 1e-14 * cpu(i))
        << "x = " << x(i) << ", d = " << d(i);
  }
}

TEST(MathMatrixCL, digamma_diff_reference_values) {
  using digamma_diff_reference_internal::references;
  const int n = references.size();
  Eigen::VectorXd x(n);
  Eigen::VectorXd d(n);
  for (int i = 0; i < n; ++i) {
    x(i) = references[i].x;
    d(i) = references[i].d;
  }
  Eigen::VectorXd res = digamma_diff_cl(x, d);
  for (int i = 0; i < n; ++i) {
    EXPECT_NEAR(res(i), references[i].value, 1e-14 * references[i].value)
        << "x = " << x(i) << ", d = " << d(i);
  }
}

TEST(MathMatrixCL, digamma_diff_edge_cases) {
  const double inf = std::numeric_limits<double>::infinity();
  Eigen::VectorXd x(8);
  x << NAN, 1.5, 0.0, -1.0, 1.5, inf, inf, 1.5;
  Eigen::VectorXd d(8);
  d << 1.0, NAN, 1.0, 1.0, -1.0, inf, 2.5, inf;
  Eigen::VectorXd res = digamma_diff_cl(x, d);
  for (int i = 0; i < 6; ++i) {
    EXPECT_TRUE(std::isnan(res(i))) << "x = " << x(i) << ", d = " << d(i);
  }
  EXPECT_EQ(res(6), 0.0);
  EXPECT_EQ(res(7), inf);
}

#endif
