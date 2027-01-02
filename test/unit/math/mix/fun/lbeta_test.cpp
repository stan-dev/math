#include <test/unit/math/test_ad.hpp>
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

TEST(mathMixScalFun, lbeta) {
  auto f = [](const auto& x1, const auto& x2) {
    using stan::math::lbeta;
    return lbeta(x1, x2);
  };

  stan::test::expect_common_nonzero_binary(f);

  stan::test::expect_ad(f, 0.5, 1.2);
  stan::test::expect_ad(f, 3.0, 6.0);
  stan::test::expect_ad(f, 3.1, 2.5);
  stan::test::expect_ad(f, 5.2, 6.7);
  stan::test::expect_ad(f, 6.7, 3.1);
  stan::test::expect_ad(f, 7.5, 1.8);
  stan::test::expect_ad(f, 12.3, 4.8);
}

TEST(mathMixScalFun, lbeta_vec) {
  auto f = [](const auto& x1, const auto& x2) {
    using stan::math::lbeta;
    return lbeta(x1, x2);
  };

  Eigen::VectorXd in1(2);
  in1 << 3, 1;
  Eigen::VectorXd in2(2);
  in2 << 0.5, 3.4;
  stan::test::expect_ad_vectorized_binary(f, in1, in2);
}

TEST(mathMixScalFun, lbeta_large_argument_derivatives) {
  // References from mpmath at 120 digits; compared as x * d/dx
  using stan::math::fvar;
  using stan::math::lbeta;
  using stan::math::var;
  struct TestValue {
    double a;
    double b;
    double d_a;
    double d_b;
  };
  const std::vector<TestValue> test_values = {
      {0x1.0000000000000p-1, 0x1.6bcc41e900000p+46, -34.199701327938065,
       -5.0000000000000126e-15},
      {0x1.8000000000000p+0, 0x1.6bcc41e900000p+46, -32.199701327938072,
       -1.4999999999999961e-14},
      {0x1.0000000000000p-1, 0x1.7d78400000000p+26, -20.384190769973788,
       -5.0000000125000003e-09},
      {0x1.9000000000000p+3, 0x1.2a05f20000000p+33, -20.540655279865543,
       -1.24999999928125e-09},
  };
  for (const auto& t : test_values) {
    const double a_d_a = t.a * t.d_a;
    const double b_d_b = t.b * t.d_b;
    const double tol_a = 1e-11 * std::max(1.0, std::fabs(a_d_a));
    const double tol_b = 1e-11 * std::max(1.0, std::fabs(b_d_b));
    for (bool swap : {false, true}) {
      var a = t.a;
      var b = t.b;
      var lp = swap ? lbeta(b, a) : lbeta(a, b);
      lp.grad();
      EXPECT_NEAR(t.a * a.adj(), a_d_a, tol_a) << t.a << ", " << t.b;
      EXPECT_NEAR(t.b * b.adj(), b_d_b, tol_b) << t.a << ", " << t.b;
      stan::math::recover_memory();

      fvar<double> a_1(t.a, 1.0);
      fvar<double> a_0(t.a, 0.0);
      fvar<double> b_1(t.b, 1.0);
      fvar<double> b_0(t.b, 0.0);
      const double d_a = swap ? lbeta(b_0, a_1).d_ : lbeta(a_1, b_0).d_;
      const double d_b = swap ? lbeta(b_1, a_0).d_ : lbeta(a_0, b_1).d_;
      EXPECT_NEAR(t.a * d_a, a_d_a, tol_a) << t.a << ", " << t.b;
      EXPECT_NEAR(t.b * d_b, b_d_b, tol_b) << t.a << ", " << t.b;
    }
  }
}

TEST(mathMixScalFun, lbeta_infinite_argument_derivative) {
  // digamma(a) - digamma(a + b) is 0 in the limit of large a
  const double inf = std::numeric_limits<double>::infinity();
  stan::math::var a = inf;
  stan::math::var lp = stan::math::lbeta(a, 2.5);
  lp.grad();
  EXPECT_EQ(lp.val(), -inf);
  EXPECT_EQ(a.adj(), 0.0);
  stan::math::recover_memory();
  stan::math::fvar<double> a_fwd(inf, 1.0);
  EXPECT_EQ(stan::math::lbeta(a_fwd, 2.5).d_, 0.0);
}
