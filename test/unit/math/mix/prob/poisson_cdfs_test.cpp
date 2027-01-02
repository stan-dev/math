#include <stan/math/mix.hpp>
#include <test/unit/math/test_ad.hpp>

TEST_F(AgradRev, mathMixScalFun_poisson_cdfs) {
  auto cdf
      = [](const auto& lambda) { return stan::math::poisson_cdf(3, lambda); };
  stan::test::expect_ad(cdf, 6.5);
  auto lcdf
      = [](const auto& lambda) { return stan::math::poisson_lcdf(3, lambda); };
  stan::test::expect_ad(lcdf, 2.0);
  stan::test::expect_ad(lcdf, 900.0);
  auto lccdf = [](const auto& lambda) {
    return stan::math::poisson_lccdf(300, lambda);
  };
  stan::test::expect_ad(lccdf, 30.0);
}
