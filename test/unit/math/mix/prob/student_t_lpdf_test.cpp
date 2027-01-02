#include <test/unit/math/test_ad.hpp>

TEST(mathMixScalFun, student_t_lpdf_nu_around_series_threshold) {
  auto f = [](const auto& y, const auto& nu) {
    return stan::math::student_t_lpdf(y, nu, 0.3, 1.2);
  };
  Eigen::VectorXd y(4);
  y << 0.5, -1.3, 2.1, 0.7;
  Eigen::VectorXd nu(4);
  nu << 2.5, 39.9, 40.1, 300.0;
  stan::test::expect_ad(f, y, nu);
}
