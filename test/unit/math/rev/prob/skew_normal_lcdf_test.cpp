#include <stan/math/rev.hpp>
#include <test/unit/math/rev/util.hpp>
#include <test/unit/math/rev/prob/skew_normal_cdf_test_helpers.hpp>
#include <gtest/gtest.h>
#include <cmath>
#include <vector>

namespace skew_normal_lcdf_test {

using skew_normal_cdf_test::ref_row;

// clang-format off
// NOLINTBEGIN(whitespace/line_length)
// z < 0 and alpha > 0: Phi(z) - 2 T(z, alpha) cancels
const std::vector<ref_row> short_tail = {
  {-1.0, 0.0, 1.0, 10.0, -58.591263384976217, 102.94417817175902, -102.94417817175902, 102.94417817175902, -10.292474347248229},
  {-1.5, 0.0, 1.0, 5.0, -36.122320271091644, 40.271258082380923, -40.271258082380923, 60.406887123571384, -11.816464401459614},
  {-4.0, 0.0, 1.0, 2.0, -46.258745719683616, 20.48140102231737, -20.48140102231737, 81.925604089269479, -33.267399431313681},
  {-0.3, 0.0, 1.0, 20.0, -25.847782710226922, 126.49748260419822, -126.49748260419822, 37.949244781259463, -1.9427245539567025},
  {-8.0, 0.0, 1.0, 1.0, -70.0268743198291, 16.242736224472225, -16.242736224472225, 129.9418897957778, -65.956620014445561},
  {-30.0, 0.0, 1.0, 0.5, -569.98328250194864, 37.566259867497551, -37.566259867497551, 1126.9877960249265, -452.78122634853445},
  {-40.0, 0.0, 1.0, 0.1, -814.28589778635187, 40.44750446065164, -40.44750446065164, 1617.9001784260656, -169.22303349079141},
  {-0.001, 0.0, 1.0, 10000.0, -64.989254270556036, 1.0194383133447667e+5, -1.0194383133447667e+5, 101.94383133447667, -0.010294383031485114},
  {-1.0, 2.0, 3.0, 10.0, -58.591263384976217, 34.314726057253007, -34.314726057253007, 34.314726057253007, -10.292474347248229},
};

// alpha > 1 outside the short tail
const std::vector<ref_row> large_alpha = {
  {1e-08, 0.0, 1.0, 1000.0, -8.0524729650477151, 1253.3088471252344, -1253.3088471252344, -1.2533088471252344e-5, -9.9998680025379521e-4},
  {-0.5, 0.0, 1.0, 4.0, -6.5537546798400579, 11.243374181650123, -11.243374181650123, 5.6216870908250613, -1.5695853087783158},
  {0.7, 0.0, 1.0, 2.5, -0.65454488357280261, 1.153579725920523, -1.153579725920523, -0.80750580814436608, -0.014300847594313707},
};

// alpha <= 1 outside the short tail
const std::vector<ref_row> small_alpha = {
  {-2.0, 0.0, 1.0, 0.5, -5.2030115545466701, 3.1149046969528357, -3.1149046969528357, 6.2298093939056714, -3.8005208281618404},
  {-0.5, 0.0, 1.0, -2.0, -0.52475764856158949, 1.0012132522892172, -1.0012132522892172, 0.50060662614460858, -0.057589780452459821},
  {1.2, 0.3, 0.8, 0.9, -0.272577298571282, 0.58738745536999308, -0.58738745536999308, -0.66081088729124216, -0.073470592302399931},
};
// NOLINTEND
// clang-format on

auto lcdf
    = [](const auto& y, const auto& mu, const auto& sigma, const auto& alpha) {
        return stan::math::skew_normal_lcdf(y, mu, sigma, alpha);
      };

}  // namespace skew_normal_lcdf_test

TEST_F(AgradRev, ProbDistributionsSkewNormal_lcdf_short_tail) {
  using skew_normal_lcdf_test::lcdf;
  skew_normal_cdf_test::expect_rows(skew_normal_lcdf_test::short_tail, lcdf);
}

TEST_F(AgradRev, ProbDistributionsSkewNormal_lcdf_large_alpha) {
  using skew_normal_lcdf_test::lcdf;
  skew_normal_cdf_test::expect_rows(skew_normal_lcdf_test::large_alpha, lcdf);
}

TEST_F(AgradRev, ProbDistributionsSkewNormal_lcdf_small_alpha) {
  using skew_normal_lcdf_test::lcdf;
  skew_normal_cdf_test::expect_rows(skew_normal_lcdf_test::small_alpha, lcdf);
}

TEST_F(AgradRev, ProbDistributionsSkewNormal_lcdf_infinite_y) {
  using stan::math::INFTY;
  using stan::math::var;
  std::vector<var> y{INFTY, -INFTY, 0.5};
  var alpha = 2.0;
  var lp = stan::math::skew_normal_lcdf(y, 0.0, 1.0, alpha);
  EXPECT_EQ(-INFTY, lp.val());
  lp.grad();
  EXPECT_EQ(0.0, y[0].adj());
  EXPECT_EQ(0.0, y[1].adj());
  EXPECT_TRUE(std::isfinite(alpha.adj()));
}
