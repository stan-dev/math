#include <stan/math/mix.hpp>
#include <test/unit/math/test_ad.hpp>
#include <cmath>
#include <utility>
#include <vector>

TEST_F(AgradRev, mathMixScalFun_neg_binomial_2_log_glm_lpmf) {
  auto f = [](const auto y, const auto& x) {
    return [=](const auto& alpha, const auto& beta, const auto& phi) {
      return stan::math::neg_binomial_2_log_glm_lpmf(y, x, alpha, beta, phi);
    };
  };
  auto f2 = [](const auto y, const auto& phi) {
    return [=](const auto& x, const auto& alpha, const auto& beta) {
      return stan::math::neg_binomial_2_log_glm_lpmf(y, x, alpha, beta, phi);
    };
  };

  std::vector<int> y{0, 1};
  Eigen::MatrixXd x = Eigen::MatrixXd::Random(2, 2);
  Eigen::RowVectorXd x_rowvec = x.row(0);
  Eigen::VectorXd alpha = Eigen::VectorXd::Random(2);
  Eigen::VectorXd beta = Eigen::VectorXd::Random(2);
  double phi = 1.5;
  Eigen::VectorXd phi_vec(2);
  phi_vec << 1.5, 40.0;
  auto f3 = [](const auto y, const auto& x, const auto& alpha) {
    return [=](const auto& beta, const auto& phi) {
      return stan::math::neg_binomial_2_log_glm_lpmf(y, x, alpha, beta, phi);
    };
  };

  stan::test::expect_ad(f(y[0], x), alpha, beta, phi);
  stan::test::expect_ad(f(y[0], x), alpha[0], beta, phi);
  stan::test::expect_ad(f(y[0], x_rowvec), alpha, beta, phi);
  stan::test::expect_ad(f(y[0], x_rowvec), alpha[0], beta, phi);

  stan::test::expect_ad(f2(y, phi), x, alpha, beta);
  stan::test::expect_ad(f2(y, phi), x, alpha[0], beta);
  stan::test::expect_ad(f2(y, phi), x_rowvec, alpha, beta);
  stan::test::expect_ad(f2(y, phi), x_rowvec, alpha[0], beta);

  stan::test::expect_ad(f3(y, x, alpha), beta, phi);
  stan::test::expect_ad(f3(y, x, alpha), beta, phi_vec);
}

// x is a column vector: a design matrix with a single attribute
TEST_F(AgradRev, mathMixScalFun_neg_binomial_2_log_glm_lpmf_x_column_vector) {
  std::vector<int> y{0, 1};
  auto f = [y](const auto& x, const auto& alpha, const auto& beta) {
    return stan::math::neg_binomial_2_log_glm_lpmf(y, x, alpha, beta, 1.5);
  };

  Eigen::VectorXd x = Eigen::VectorXd::Random(2);
  Eigen::VectorXd alpha = Eigen::VectorXd::Random(2);
  Eigen::VectorXd beta = Eigen::VectorXd::Random(1);

  stan::test::expect_ad(f, x, alpha, beta);
}

TEST_F(AgradRev, mathMixScalFun_neg_binomial_2_log_glm_lpmf_theta_hessian) {
  // (theta, second derivative in theta) at y = 1, from mpmath at 100 digits;
  // the last point is theta = log(phi)
  using stan::math::fvar;
  using stan::math::var;
  const double phi = 0.07;
  const std::vector<std::pair<double, double>> references
      = {{35.0, -4.7225324533500949e-17},
         {27.0, -1.4077670835874031e-13},
         {std::log(phi), -0.25 * (1.0 + phi)}};
  const std::vector<int> y{1};
  Eigen::MatrixXd x = Eigen::MatrixXd::Ones(1, 1);
  Eigen::VectorXd beta = Eigen::VectorXd::Zero(1);
  for (const auto& ref : references) {
    fvar<var> alpha(ref.first, 1.0);
    fvar<var> lp
        = stan::math::neg_binomial_2_log_glm_lpmf(y, x, alpha, beta, phi);
    lp.d_.grad();
    EXPECT_NEAR(alpha.val_.adj(), ref.second, 1e-10 * std::fabs(ref.second))
        << "theta = " << ref.first;
    stan::math::recover_memory();
  }
}
