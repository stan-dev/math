#include <stan/math/prim.hpp>
#include <gtest/gtest.h>
#include <vector>

TEST(ProbGamma, cdf_log_matches_lcdf) {
  double y = 0.8;
  double alpha = 1.1;
  double beta = 2.3;

  EXPECT_FLOAT_EQ((stan::math::gamma_lcdf(y, alpha, beta)),
                  (stan::math::gamma_cdf_log(y, alpha, beta)));
  EXPECT_FLOAT_EQ(
      (stan::math::gamma_lcdf<double, double, double>(y, alpha, beta)),
      (stan::math::gamma_cdf_log<double, double, double>(y, alpha, beta)));
}

TEST(ProbGamma, lcdf_infinite_y_contributes_zero) {
  const std::vector<double> y{stan::math::INFTY, 0.8};
  EXPECT_FLOAT_EQ(stan::math::gamma_lcdf(0.8, 1.1, 2.3),
                  stan::math::gamma_lcdf(y, 1.1, 2.3));
}

TEST(ProbGamma, cdfs_int_arguments) {
  EXPECT_DOUBLE_EQ(stan::math::gamma_cdf(2.0, 3.0, 2.0),
                   stan::math::gamma_cdf(2, 3, 2));
  EXPECT_DOUBLE_EQ(stan::math::gamma_lcdf(2.0, 3.0, 2.0),
                   stan::math::gamma_lcdf(2, 3, 2));
  EXPECT_DOUBLE_EQ(stan::math::gamma_lccdf(2.0, 3.0, 2.0),
                   stan::math::gamma_lccdf(2, 3, 2));
}
