#include <stan/math/rev.hpp>
#include <test/unit/math/rev/util.hpp>
#include <gtest/gtest.h>
#include <array>
#include <cmath>
#include <vector>

TEST_F(AgradRev, ProbDistributionsBeta_lcdf_large_beta_d_y) {
  using stan::math::var;
  // Columns: y, alpha, beta, beta_lcdf(y | alpha, beta) and its derivative
  // with respect to y, from mpmath.
  const std::vector<std::array<double, 5>> rows{{
      {1.862645149230957e-09, 2.0, 1073741824.0, -0.5208858063911924,
       489281430.6449945},
      {2.3283064365386963e-10, 2.0, 2147483648.0, -2.40568139077329,
       7219826854.641048},
  }};
  // MinGW on Windows x64 has relative errors up to about 2e-8 here.
  const double tol = 1e-7;
  for (const auto& r : rows) {
    SCOPED_TRACE(::testing::Message() << "beta = " << r[2]);
    var y = r[0];
    var lp = stan::math::beta_lcdf(y, r[1], r[2]);
    lp.grad();
    EXPECT_NEAR(r[3], lp.val(), tol * std::fabs(r[3]));
    EXPECT_NEAR(r[4], y.adj(), tol * r[4]);
    stan::math::recover_memory();
  }
}
