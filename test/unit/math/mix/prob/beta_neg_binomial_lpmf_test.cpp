#include <stan/math/mix.hpp>
#include <test/unit/math/test_ad.hpp>
#include <cmath>

TEST_F(AgradRev, mathMixScalFun_beta_neg_binomial_lpmf_large_shapes) {
  // log shapes near log(2000), so that the derivatives are not small
  auto f = [](const int n) {
    return [=](const auto& log_r, const auto& log_alpha, const auto& log_beta) {
      using stan::math::exp;
      return stan::math::beta_neg_binomial_lpmf(n, exp(log_r), exp(log_alpha),
                                                exp(log_beta));
    };
  };
  stan::test::expect_ad(f(57), 7.6, 7.7, 7.5);
  stan::test::expect_ad(f(0), 7.6, 7.7, 7.5);
  stan::test::expect_ad(f(5), 2.0, 7.7, 9.5);
}
