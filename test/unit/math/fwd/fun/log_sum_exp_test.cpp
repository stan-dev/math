#include <stan/math/fwd.hpp>
#include <gtest/gtest.h>

#include <cmath>

TEST(AgradFwd, log_sum_exp_derivative_does_not_overflow) {
  using stan::math::log_sum_exp;
  using stan::math::vector_fd;

  Eigen::VectorXd val(3);
  val << 1000.0, 1001.0, 999.0;

  Eigen::VectorXd d(3);
  d << 1.0, 2.0, 3.0;

  vector_fd x = stan::math::to_fvar(val, d);

  auto y = log_sum_exp(x);

  const double denom = std::exp(-1.0) + 1.0 + std::exp(-2.0);
  EXPECT_NEAR(1001.0 + std::log(denom), y.val(), 1e-12);

  const double p0 = std::exp(-1.0) / denom;
  const double p1 = 1.0 / denom;
  const double p2 = std::exp(-2.0) / denom;
  EXPECT_NEAR(p0 + 2.0 * p1 + 3.0 * p2, y.d(), 1e-12);
}
