#include <stan/math/prim.hpp>
#include <gtest/gtest.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <string>
#include <vector>

namespace {
struct tail_reference {
  std::array<double, 3> args;
  std::array<double, 3> lower;
  std::array<double, 3> upper;
};

void expect_rel(const std::array<double, 3>& expected,
                const std::array<double, 3>& actual) {
  for (int i = 0; i < 3; ++i) {
    SCOPED_TRACE("output " + std::to_string(i));
    const double tol = 1e-9 * std::max(std::fabs(expected[i]), 1e-300);
    EXPECT_NEAR(expected[i], actual[i], tol);
  }
}
}  // namespace

// Rows (a, z, log(z)), then the three outputs for P and for Q, with 100 digits.
// They cover Boost, both fractions, and small, large and underflowing values.
TEST(MathPrimScalFun, log_gamma_tail_reference) {
  using stan::math::internal::log_gamma_tail;
  const std::vector<tail_reference> rows{
      {{5, 3, 1.0986122886681098},
       {-1.6888234106208755, -0.72025060935448004, 1.0038310236134782},
       {-0.20424421847868438, 0.16320711327989101, -0.48074816852871277}},
      {{1e-10, 0.5, -0.69314718055994529},
       {-5.5977359482116615e-11, -0.5597735948661714, -23.525850929896073},
       {-23.606073801932833, 10000000000.524103, 0.080222871980783872}},
      {{5, 8, 2.0794415416798357},
       {-0.10495215514504903, -0.082393044548980082, -0.67589396680371694},
       {-2.3062678611973002, 0.74457734004686882, 1.5254217392485343}},
      {{300, 30, 3.4011973816621555},
       {-424.44168451791086, -2.3046181787927216, 5.598831546145667},
       {-4.6485608914435285e-185, 1.0713157935645655e-184,
        -418.84285297176518}},
      {{10, 1000, 6.9077552789821368},
       {0, 0, -943.72427469026013},
       {-950.6229983701561, 4.6570107370619178, 6.8987236798959808}},
      {{10000000000, 10000100000, 23.025860929890456},
       {-0.1727537790186566, -2.8759949160611272e-06, 10.266744044084213},
       {-1.8410216450346824, 1.5251327343160943e-05, 11.935011910100238}},
      {{0.5, 0, -921.03403719761827},
       {-460.39623636117389, -921.07052717159685, -0.69314718055994531},
       {-1.1283791670955126e-200, 1.0393167942861111e-197,
        -461.08938354173384}}};
  for (const auto& [args, lower, upper] : rows) {
    const auto [a, z, log_z] = args;
    SCOPED_TRACE("a = " + std::to_string(a) + ", z = " + std::to_string(z));
    expect_rel(lower, log_gamma_tail<false, true, true>("f", "a", a, z, log_z));
    expect_rel(upper, log_gamma_tail<true, true, true>("f", "a", a, z, log_z));
  }
}
