#include <stan/math/mix.hpp>
#include <test/unit/math/test_ad.hpp>
#include <test/unit/util.hpp>
#include <stdexcept>

TEST_F(AgradRev, mathMixScalFun_normal_lpdf) {
  auto f = [](const double mu, const double sigma) {
    return [=](const auto& y) { return stan::math::normal_lpdf(y, mu, sigma); };
  };

  stan::test::expect_ad(f(0, 1), -2.3);
  stan::test::expect_ad(f(0, 1), 0.0);
  stan::test::expect_ad(f(0, 1), 1.7);
}

TEST_F(AgradRev, mathMixScalFun_normal_lpdf_vectors) {
  auto f = [](const auto& y, const auto& mu, const auto& sigma) {
    return stan::math::normal_lpdf(y, mu, sigma);
  };
  Eigen::VectorXd y(3);
  y << -0.3, 1.2, 2.5;
  Eigen::VectorXd mu(3);
  mu << 0.1, -0.4, 2.0;
  Eigen::VectorXd sigma(3);
  sigma << 0.5, 1.3, 2.2;
  stan::test::expect_ad(f, y, mu, sigma);
  stan::test::expect_ad(f, y, mu, 1.7);
  stan::test::expect_ad(f, y, 0.2, sigma);
  stan::test::expect_ad(f, 0.4, mu, sigma);
  stan::test::expect_ad(f, y, 0.2, 1.7);
  stan::test::expect_ad(f, 0.4, 0.2, sigma);
}

TEST_F(AgradRev, mathMixScalFun_normal_lpdf_invalid_vector_element) {
  using stan::math::INFTY;
  using stan::math::normal_lpdf;
  using stan::math::NOT_A_NUMBER;
  using stan::math::to_var;
  using varmat = stan::math::var_value<Eigen::VectorXd>;
  using vector_fd = Eigen::Matrix<stan::math::fvar<double>, -1, 1>;
  Eigen::VectorXd x(3);
  x << 0.5, -0.2, 1.0;
  Eigen::VectorXd y_nan = x;
  y_nan[1] = NOT_A_NUMBER;
  Eigen::VectorXd mu_inf = x;
  mu_inf[0] = -INFTY;
  const char* y_msg
      = "normal_lpdf: Random variable[2] is nan, but must be not nan!";
  const char* mu_msg
      = "normal_lpdf: Location parameter[1] is -inf, but must be finite!";
  EXPECT_THROW_MSG(normal_lpdf(y_nan, to_var(x), 1.0), std::domain_error,
                   y_msg);
  EXPECT_THROW_MSG(normal_lpdf(varmat(y_nan), x, 1.0), std::domain_error,
                   y_msg);
  EXPECT_THROW_MSG(normal_lpdf(to_var(x), mu_inf, 1.0), std::domain_error,
                   mu_msg);
  EXPECT_THROW_MSG(normal_lpdf(x, varmat(mu_inf), 1.0), std::domain_error,
                   mu_msg);
  EXPECT_THROW_MSG(
      normal_lpdf(y_nan, vector_fd(x.cast<stan::math::fvar<double>>()), 1.0),
      std::domain_error, y_msg);
}
