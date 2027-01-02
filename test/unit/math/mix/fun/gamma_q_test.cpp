#include <test/unit/math/test_ad.hpp>
#include <cmath>
#include <limits>

TEST(mathMixScalFun, gammaQ) {
  auto f = [](const auto& x1, const auto& x2) {
    return stan::math::gamma_q(x1, x2);
  };
  stan::test::expect_ad(f, 0.5001, 1.0001);
  stan::test::expect_ad(f, 0.5, 1.0);
  stan::test::expect_ad(f, 1.0, 1.0);

  double nan = std::numeric_limits<double>::quiet_NaN();
  stan::test::expect_ad(f, 1.0, nan);
  stan::test::expect_ad(f, nan, 1.0);
  stan::test::expect_ad(f, nan, nan);

  // z far above 700, where a series in powers of z overflows
  stan::test::expect_value(f, 8.01006, 2.47579e+215);
}

// References from mpmath at 80 digits.
TEST(mathMixScalFun, gammaQ_fwd_tails) {
  using stan::math::fvar;
  using stan::math::gamma_q;

  const double d_a = 5.71509832058708679e-129;
  const fvar<double> shape = gamma_q(fvar<double>(1.5, 1.0), 300.0);
  ASSERT_TRUE(std::isfinite(shape.d_));
  EXPECT_NEAR(d_a, shape.d_, 1e-10 * std::fabs(d_a));

  // tgamma(a) overflows
  const double d_z = -2.00507038377120400e-05;
  const fvar<double> large_a = gamma_q(200.0, fvar<double>(150.0, 1.0));
  ASSERT_TRUE(std::isfinite(large_a.d_));
  EXPECT_NEAR(d_z, large_a.d_, 1e-12 * std::fabs(d_z));

  EXPECT_FLOAT_EQ(-1.0, gamma_q(1.0, fvar<double>(0.0, 1.0)).d_);
  EXPECT_FLOAT_EQ(-1.0, gamma_q(fvar<double>(1.0), fvar<double>(0.0, 1.0)).d_);

  // log Q(alpha, beta * y) at y = 12, alpha = 3, beta = 3, all tangents 1
  const fvar<double> log_q
      = log(gamma_q(fvar<double>(3.0, 1.0), fvar<double>(36.0, 15.0)));
  EXPECT_NEAR(-29.4705811617377747, log_q.val_, 1e-10);
  ASSERT_TRUE(std::isfinite(log_q.d_));
  EXPECT_NEAR(-11.5005397823109051, log_q.d_, 1e-9);
}

TEST(MathFunctions, gammaQ_vec) {
  auto f = [](const auto& x1, const auto& x2) {
    using stan::math::gamma_q;
    return gamma_q(x1, x2);
  };

  Eigen::VectorXd in1(2);
  in1 << 3, 1;
  Eigen::VectorXd in2(2);
  in2 << 0.5, 3.4;
  stan::test::expect_ad_vectorized_binary(f, in1, in2);
}
