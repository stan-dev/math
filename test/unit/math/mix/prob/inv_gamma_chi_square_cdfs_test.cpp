#include <stan/math/mix.hpp>
#include <test/unit/math/test_ad.hpp>

TEST_F(AgradRev, mathMixScalFun_chi_square_lcdf) {
  auto f = [](const auto& y, const auto& nu) {
    return stan::math::chi_square_lcdf(y, nu);
  };
  stan::test::expect_ad(f, 8.0, 3.0);
  stan::test::expect_ad(f, 2.0, 6.0);
}

TEST_F(AgradRev, mathMixScalFun_inv_gamma_lcdf) {
  auto f = [](const auto& y, const auto& alpha, const auto& beta) {
    return stan::math::inv_gamma_lcdf(y, alpha, beta);
  };
  stan::test::expect_ad(f, 0.4, 2.0, 1.5);
  stan::test::expect_ad(f, 2.0, 3.0, 1.0);
}

TEST_F(AgradRev, mathMixScalFun_inv_chi_square_lccdf) {
  auto f = [](const auto& y, const auto& nu) {
    return stan::math::inv_chi_square_lccdf(y, nu);
  };
  stan::test::expect_ad(f, 0.1, 3.0);
  stan::test::expect_ad(f, 1.0, 4.0);
}

TEST_F(AgradRev, mathMixScalFun_scaled_inv_chi_square_cdf) {
  auto f = [](const auto& y, const auto& nu, const auto& s) {
    return stan::math::scaled_inv_chi_square_cdf(y, nu, s);
  };
  stan::test::expect_ad(f, 0.5, 3.0, 1.0);
  stan::test::expect_ad(f, 2.0, 4.0, 0.8);
}
