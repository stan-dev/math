#include <stan/math/fwd.hpp>
#include <test/unit/util.hpp>
#include <gtest/gtest.h>

#include <cmath>
#include <limits>

TEST(AgradFwd, log_softmax_large_dynamic_range) {
  using stan::math::fvar;
  using stan::math::log_softmax;
  using stan::math::vector_fd;

  Eigen::VectorXd val(3);
  val << 0, -100, -1000;

  Eigen::VectorXd d(3);
  d << 1, 2, 3;

  vector_fd x = stan::math::to_fvar(val, d);

  auto y = log_softmax(x);

  EXPECT_MATRIX_EQ(y.val(), val);
  EXPECT_MATRIX_EQ(y.d(), d.array() - (1.0 + 2.0 * std::exp(-100.0)));
}

TEST(AgradFwd, log_softmax_many_small_probabilities) {
  using stan::math::log_softmax;
  using stan::math::vector_fd;

  constexpr int n = 501;
  Eigen::VectorXd val = Eigen::VectorXd::Constant(n, -36.0);
  val(0) = 0.0;
  Eigen::VectorXd d = Eigen::VectorXd::Constant(n, 2.0);
  d(0) = 1.0;

  vector_fd x = stan::math::to_fvar(val, d);

  auto y = log_softmax(x);

  const double lse = std::log1p(500.0 * std::exp(-36.0));
  EXPECT_MATRIX_NEAR(y.val(), val.array() - lse, 1e-14);

  const double p_small = std::exp(-36.0) / (1.0 + 500.0 * std::exp(-36.0));
  const double p_large = 1.0 / (1.0 + 500.0 * std::exp(-36.0));
  const double tangent = p_large + 500.0 * 2.0 * p_small;
  EXPECT_MATRIX_NEAR(y.d(), d.array() - tangent, 1e-12);
}

TEST(AgradFwd, log_softmax_positive_infinity_consistent_with_prim) {
  using stan::math::log_softmax;
  using stan::math::vector_fd;

  constexpr double inf = std::numeric_limits<double>::infinity();

  Eigen::VectorXd val(4);
  val << 1.0, 2.0, 3.0, inf;

  Eigen::VectorXd d(4);
  d << 1.0, 2.0, 3.0, 4.0;

  vector_fd x = stan::math::to_fvar(val, d);

  auto y = log_softmax(x);

  EXPECT_EQ(-inf, y(0).val());
  EXPECT_EQ(-inf, y(1).val());
  EXPECT_EQ(-inf, y(2).val());
  EXPECT_TRUE(std::isnan(y(3).val()));
}
