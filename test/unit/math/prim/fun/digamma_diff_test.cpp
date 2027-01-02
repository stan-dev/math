#include <stan/math/prim.hpp>
#include <test/unit/math/prim/fun/digamma_diff_reference.hpp>
#include <gtest/gtest.h>
#include <cmath>
#include <limits>

TEST(MathFunctions, digamma_diff_special_cases) {
  using stan::math::digamma_diff;
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const double inf = std::numeric_limits<double>::infinity();

  EXPECT_TRUE(std::isnan(digamma_diff(nan, 1.0)));
  EXPECT_TRUE(std::isnan(digamma_diff(1.0, nan)));
  EXPECT_EQ(digamma_diff(2.5, 0.0), 0.0);
  EXPECT_EQ(digamma_diff(1e18, 0), 0.0);
  EXPECT_EQ(digamma_diff(2.5, inf), inf);
  EXPECT_EQ(digamma_diff(inf, 2.5), 0.0);
  EXPECT_TRUE(std::isnan(digamma_diff(inf, inf)));
  EXPECT_THROW(digamma_diff(0.0, 1.0), std::domain_error);
  EXPECT_THROW(digamma_diff(-1.5, 1.0), std::domain_error);
  EXPECT_THROW(digamma_diff(1.0, -0.5), std::domain_error);
}

TEST(MathFunctions, digamma_diff_integer_offset) {
  // psi(x + k) - psi(x) = sum_{j < k} 1 / (x + j), exactly 1 / x for k = 1
  using stan::math::digamma_diff;
  for (double x : {1e-300, 0.25, 1.0, 3.7, 9.5, 10.0, 47.0, 1e8, 1e300}) {
    EXPECT_EQ(digamma_diff(x, 1), 1.0 / x) << "x = " << x;
    EXPECT_EQ(digamma_diff(x, 1.0), 1.0 / x) << "x = " << x;
    double sum = 0;
    for (int k = 1; k <= 20; ++k) {
      sum += 1.0 / (x + k - 1);
      EXPECT_NEAR(digamma_diff(x, k), sum, 2e-15 * sum)
          << "x = " << x << ", k = " << k;
    }
  }
}

TEST(MathFunctions, digamma_diff_reference_values) {
  for (const auto& ref : digamma_diff_reference_internal::references) {
    EXPECT_NEAR(stan::math::digamma_diff(ref.x, ref.d), ref.value,
                1e-15 * ref.value)
        << "x = " << ref.x << ", d = " << ref.d;
  }
}
