#include <stan/math/mix.hpp>
#include <test/unit/math/test_ad.hpp>
#include <cmath>

TEST_F(AgradRev, mathMixScalFun_beta_binomial_lpmf_large_shapes) {
  // log shapes near log(2000), so that the derivatives are not small
  auto f = [](const int n, const int N) {
    return [=](const auto& log_alpha, const auto& log_beta) {
      using stan::math::exp;
      return stan::math::beta_binomial_lpmf(n, N, exp(log_alpha),
                                            exp(log_beta));
    };
  };
  stan::test::expect_ad(f(57, 117), 7.6, 7.7);
  stan::test::expect_ad(f(0, 20), 7.6, 7.7);
  stan::test::expect_ad(f(20, 20), 7.6, 9.5);
}
