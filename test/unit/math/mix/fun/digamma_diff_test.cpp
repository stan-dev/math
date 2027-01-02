#include <test/unit/math/test_ad.hpp>
#include <cmath>
#include <vector>

TEST(mathMixScalFun, digamma_diff) {
  auto f = [](const auto& x, const auto& d) {
    return stan::math::digamma_diff(x, d);
  };
  // both sides of the shift threshold x = 10, integer and real offsets
  stan::test::expect_ad(f, 0.5, 1.0);
  stan::test::expect_ad(f, 2.3, 0.5);
  stan::test::expect_ad(f, 2.3, 12.5);
  stan::test::expect_ad(f, 9.5, 3.0);
  stan::test::expect_ad(f, 9.5, 3);
  stan::test::expect_ad(f, 10.5, 0.25);
  stan::test::expect_ad(f, 25.0, 57.0);
  stan::test::expect_ad(f, 1e3, 117.0);
  // invalid arguments throw for every type
  stan::test::expect_ad(f, -1.0, 2.0);
  stan::test::expect_ad(f, 2.0, -1.0);
}

TEST(mathMixScalFun, digamma_diff_vec) {
  auto f = [](const auto& x, const auto& d) {
    return stan::math::digamma_diff(x, d);
  };
  Eigen::VectorXd x(3);
  x << 0.5, 9.5, 25.0;
  Eigen::VectorXd d(3);
  d << 2.5, 12.5, 0.3;
  stan::test::expect_ad_vectorized_binary(f, x, d);
}

TEST(mathMixScalFun, digamma_diff_large_argument_derivatives) {
  // trigamma(x + d) - trigamma(x) and trigamma(x + d) from mpmath
  struct Reference {
    double x;
    double d;
    double d_x;
    double d_d;
  };
  const std::vector<Reference> references = {
      {100000000.0, 0.5, -5.000000025e-17, 9.9999999999999999e-9},
      {100000000.0, 57.0, -5.6999968080018035e-15, 9.9999943500031922e-9},
      {1000000000000000.0, 2.5, -2.4999999999999962e-30, 9.99999999999998e-16},
      {12.5, 10000000000.0, -0.083285224501578371, 9.999999988e-11},
  };
  for (const auto& ref : references) {
    stan::math::var x = ref.x;
    stan::math::var d = ref.d;
    stan::math::digamma_diff(x, d).grad();
    EXPECT_NEAR(x.adj(), ref.d_x, 1e-13 * std::fabs(ref.d_x)) << ref.x;
    EXPECT_NEAR(d.adj(), ref.d_d, 1e-13 * ref.d_d) << ref.x;
    stan::math::recover_memory();
  }
}
