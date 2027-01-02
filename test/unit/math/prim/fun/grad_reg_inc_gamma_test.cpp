#include <stan/math/prim.hpp>
#include <gtest/gtest.h>
#include <array>
#include <cmath>
#include <stdexcept>

// converge
TEST(MathPrimScalFun, grad_reg_inc_gamma_1) {
  double alpha = 1.1;
  double z = 0.2;
  double g = stan::math::tgamma(alpha);
  double dig = stan::math::digamma(alpha);
  EXPECT_NEAR(0.31416364892410884,
              stan::math::grad_reg_inc_gamma(alpha, z, g, dig, 1e-10), 1e-8);
}
// converge
TEST(MathPrimScalFun, grad_reg_inc_gamma_2) {
  double alpha = 1.1;
  double z = 2.0;
  double g = stan::math::tgamma(alpha);
  double dig = stan::math::digamma(alpha);
  EXPECT_NEAR(0.2350546737889920,
              stan::math::grad_reg_inc_gamma(alpha, z, g, dig, 1e-10), 1e-8);
}
// converge
TEST(MathPrimScalFun, grad_reg_inc_gamma_3) {
  double alpha = 2.5;
  double z = 1.3;
  double g = stan::math::tgamma(alpha);
  double dig = stan::math::digamma(alpha);
  EXPECT_NEAR(0.22962689833555939,
              stan::math::grad_reg_inc_gamma(alpha, z, g, dig, 1e-10), 1e-8);
}
// converge
TEST(MathPrimScalFun, grad_reg_inc_gamma_4) {
  double alpha = 2.5;
  double z = 30;
  double g = stan::math::tgamma(alpha);
  double dig = stan::math::digamma(alpha);
  EXPECT_NEAR(3.3205e-11,
              stan::math::grad_reg_inc_gamma(alpha, z, g, dig, 1e-10), 1e-8);
}
// converge
TEST(MathPrimScalFun, grad_reg_inc_gamma_5) {
  double alpha = 9;
  double z = 10;
  double g = stan::math::tgamma(alpha);
  double dig = stan::math::digamma(alpha);
  EXPECT_NEAR(0.120855166827777,
              stan::math::grad_reg_inc_gamma(alpha, z, g, dig, 1e-10), 4e-7);
}
// converge
TEST(MathPrimScalFun, grad_reg_inc_gamma_6) {
  double alpha = 10.0;
  double z = 9.0;
  double g = stan::math::tgamma(alpha);
  double dig = stan::math::digamma(alpha);
  EXPECT_NEAR(0.1270365119242684,
              stan::math::grad_reg_inc_gamma(alpha, z, g, dig, 1e-12), 1e-8);
}

// Rows a, z, d/da Q(a, z) from mpmath at 80 digits by two routes.
TEST(MathPrimScalFun, grad_reg_inc_gamma_reference) {
  const std::array<std::array<double, 3>, 10> rows{
      {{0.5, 0.25, 7.97947316783222941e-01},
       {8.0, 4.0, 4.21220900217986691e-02},
       {9.0, 10.0, 1.20855166827777014e-01},
       {20.0, 20.0, 8.95792055391225334e-02},
       {170.0, 100.0, 6.61200020243054050e-11},
       {180.0, 180.0, 2.97491740225716214e-02},
       {50.0, 150.0, 8.28941360740501778e-22},
       {50.0, 500.0, 5.33817508735222058e-148},
       {100000.0, 100000.0, 0.0012615673123160861},
       {1000000.0, 1001000.0, 0.00024193040952413304}}};
  for (const auto& [a, z, expected] : rows) {
    const double upper = stan::math::grad_reg_inc_gamma(
        a, z, stan::math::tgamma(a), stan::math::digamma(a));
    const double lower = stan::math::grad_reg_lower_inc_gamma(a, z);
    ASSERT_TRUE(std::isfinite(upper)) << "a = " << a << ", z = " << z;
    EXPECT_NEAR(expected, upper, 1e-10 * expected)
        << "a = " << a << ", z = " << z;
    EXPECT_NEAR(-expected, lower, 1e-10 * expected)
        << "a = " << a << ", z = " << z;
  }
}

TEST(MathPrimScalFun, grad_reg_inc_gamma_edges) {
  using stan::math::grad_reg_inc_gamma;
  using stan::math::grad_reg_lower_inc_gamma;
  const double inf = stan::math::INFTY;
  const double nan = stan::math::NOT_A_NUMBER;
  EXPECT_EQ(0.0, grad_reg_inc_gamma(2.0, 0.0, 0.0, 0.0));
  EXPECT_EQ(0.0, grad_reg_lower_inc_gamma(2.0, 0.0));
  EXPECT_EQ(0.0, grad_reg_inc_gamma(2.0, inf, 0.0, 0.0));
  EXPECT_THROW(grad_reg_lower_inc_gamma(2.0, inf), std::domain_error);
  // P and Q underflow
  EXPECT_EQ(0.0, grad_reg_inc_gamma(1000.0, 1.0, 0.0, 0.0));
  EXPECT_EQ(0.0, grad_reg_inc_gamma(1.0, 1000.0, 0.0, 0.0));
  EXPECT_TRUE(std::isnan(grad_reg_inc_gamma(nan, 1.0, 0.0, 0.0)));
  EXPECT_TRUE(std::isnan(grad_reg_inc_gamma(1.0, nan, 0.0, 0.0)));
  EXPECT_TRUE(std::isnan(grad_reg_inc_gamma(1.0, 1.0, nan, 0.0)));
  EXPECT_TRUE(std::isnan(grad_reg_inc_gamma(1.0, 1.0, 0.0, nan)));
  EXPECT_THROW(grad_reg_inc_gamma(inf, 1.0, 0.0, 0.0), std::domain_error);
  EXPECT_THROW(grad_reg_inc_gamma(-1.0, inf, 0.0, 0.0), std::domain_error);
  EXPECT_THROW(grad_reg_inc_gamma(-1.0, 1.0, 0.0, 0.0), std::domain_error);
  EXPECT_THROW(grad_reg_inc_gamma(1.0, -1.0, 0.0, 0.0), std::domain_error);
  // the calculation does not converge
  EXPECT_THROW(grad_reg_inc_gamma(1e16, 1e16, 0.0, 0.0), std::domain_error);
}

TEST(MathPrimScalFun, grad_reg_inc_gamma_int_arguments) {
  using stan::math::grad_reg_inc_gamma;
  using stan::math::grad_reg_lower_inc_gamma;
  EXPECT_DOUBLE_EQ(grad_reg_lower_inc_gamma(2.0, 3.0),
                   grad_reg_lower_inc_gamma(2, 3));
  EXPECT_DOUBLE_EQ(grad_reg_inc_gamma(2.5, 3.0, 0.0, 0.0),
                   grad_reg_inc_gamma(2.5, 3, 0.0, 0.0));
}
