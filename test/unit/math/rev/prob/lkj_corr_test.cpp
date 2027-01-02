#include <stan/math.hpp>
#include <test/unit/math/rev/prob/lkj_corr_cholesky_test_functors.hpp>
#include <test/unit/math/rev/prob/test_gradients.hpp>
#include <test/unit/math/rev/util.hpp>
#include <boost/random/mersenne_twister.hpp>
#include <boost/math/distributions.hpp>
#include <gtest/gtest.h>
#include <algorithm>
#include <cmath>
#include <vector>

TEST_F(AgradRev, ProbDistributionsLkjCorr_var) {
  using stan::math::var;
  boost::random::mt19937 rng;
  int K = 4;
  Eigen::Matrix<var, Eigen::Dynamic, Eigen::Dynamic> Sigma(K, K);
  Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic> Sigma_d(K, K);
  Sigma.setZero();
  Sigma.diagonal().setOnes();
  Sigma_d.setZero();
  Sigma_d.diagonal().setOnes();
  var eta = stan::math::uniform_rng(0, 2, rng);
  var f = stan::math::do_lkj_constant(eta, K);
  EXPECT_FLOAT_EQ(f.val(), stan::math::lkj_corr_lpdf(Sigma, eta).val());
  EXPECT_FLOAT_EQ(f.val(), stan::math::lkj_corr_lpdf(Sigma_d, eta).val());
  eta = 1.0;
  double eta_d = 1.0;
  f = stan::math::do_lkj_constant(eta, K);
  EXPECT_FLOAT_EQ(f.val(), stan::math::lkj_corr_lpdf(Sigma, eta).val());
  EXPECT_FLOAT_EQ(f.val(), stan::math::lkj_corr_lpdf(Sigma, eta_d).val());
}

TEST_F(AgradRev, ProbDistributionsLkjCorrCholesky_var) {
  using stan::math::var;
  boost::random::mt19937 rng;
  int K = 4;
  Eigen::Matrix<var, Eigen::Dynamic, Eigen::Dynamic> Sigma(K, K);
  Sigma.setZero();
  Sigma.diagonal().setOnes();
  Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic> Sigma_d(K, K);
  Sigma_d.setZero();
  Sigma_d.diagonal().setOnes();
  var eta = stan::math::uniform_rng(0, 2, rng);
  var f = stan::math::do_lkj_constant(eta, K);
  EXPECT_FLOAT_EQ(f.val(),
                  stan::math::lkj_corr_cholesky_lpdf(Sigma, eta).val());
  EXPECT_FLOAT_EQ(f.val(),
                  stan::math::lkj_corr_cholesky_lpdf(Sigma_d, eta).val());
  eta = 1.0;
  double eta_d = 1.0;
  f = stan::math::do_lkj_constant(eta, K);
  EXPECT_FLOAT_EQ(f.val(),
                  stan::math::lkj_corr_cholesky_lpdf(Sigma, eta).val());
  EXPECT_FLOAT_EQ(f.val(),
                  stan::math::lkj_corr_cholesky_lpdf(Sigma, eta_d).val());
}

TEST_F(AgradRev, ProbDistributionsLkjCorrCholesky_gradients1) {
  constexpr int dim_mat = 3;
  Eigen::Matrix<double, Eigen::Dynamic, 1> x1(dim_mat);
  for (int i = 0; i < dim_mat; ++i) {
    x1(i) = i / 10.0;
  }
  stan::math::lkj_corr_cholesky_dc test_func_1(dim_mat);
  Eigen::Matrix<double, Eigen::Dynamic, 1> grad_1;
  double fx_1;
  Eigen::Matrix<double, Eigen::Dynamic, 1> grad_ad_1;
  double fx_ad_1;
  finite_diff_gradient(test_func_1, x1, fx_1, grad_1);
  gradient(test_func_1, x1, fx_ad_1, grad_ad_1);
  // autodiff gives exactly 0 at x1(0) = 0 while the finite difference has
  // ~1e-13 of rounding noise, so float equality would fail there
  test_grad_near(grad_1, grad_ad_1, 1e-10);
  EXPECT_FLOAT_EQ(fx_1, fx_ad_1);
}

TEST_F(AgradRev, ProbDistributionsLkjCorrCholesky_gradients2) {
  Eigen::Matrix<double, Eigen::Dynamic, 1> x2(1);
  x2(0) = 2.0;
  stan::math::lkj_corr_cholesky_cd test_func_2(1);
  using stan::math::finite_diff_gradient;
  using stan::math::gradient;
  Eigen::Matrix<double, Eigen::Dynamic, 1> grad;
  double fx;
  Eigen::Matrix<double, Eigen::Dynamic, 1> grad_ad;
  double fx_ad;
  finite_diff_gradient(test_func_2, x2, fx, grad);
  gradient(test_func_2, x2, fx_ad, grad_ad);
  test_grad_eq(grad, grad_ad);
  EXPECT_FLOAT_EQ(fx, fx_ad);
}

TEST_F(AgradRev, ProbDistributionsLkjCorrCholesky_gradients3) {
  constexpr int dim_mat = 3;
  Eigen::Matrix<double, Eigen::Dynamic, 1> x3(dim_mat + 1);

  x3(0) = 0.5;
  for (int i = 0; i < dim_mat; ++i) {
    x3(i + 1) = i / 10.0;
  }
  stan::math::lkj_corr_cholesky_dd test_func_3(dim_mat);
  using stan::math::finite_diff_gradient;
  using stan::math::gradient;
  Eigen::Matrix<double, Eigen::Dynamic, 1> grad;
  Eigen::Matrix<double, Eigen::Dynamic, 1> grad_ad;
  double fx;
  double fx_ad;
  finite_diff_gradient(test_func_3, x3, fx, grad);
  gradient(test_func_3, x3, fx_ad, grad_ad);
  test_grad_near(grad, grad_ad);
  EXPECT_FLOAT_EQ(fx, fx_ad);
}

TEST_F(AgradRev, ProbDistributionsLkjCorr_reference_values) {
  // mpmath at 90 digits, for the 3 x 3 identity matrix; the last point is the
  // uniform distribution
  using stan::math::var;
  struct Reference {
    double eta;
    double value;
    double d_eta;
  };
  const std::vector<Reference> references = {
      {0x1.c6bf526340000p+49, 5.0091069763591928e+1, 1.4999999999999999e-15},
      {0x1.772aa3f848000p+51, 5.1881953466300579e+1, 4.5454545454545453e-16},
      {0x1.802ba9f400000p+41, 4.1520320547827412e+1, 4.5454545454544307e-13},
      {1.0, -1.596312591138855, 1.3862943611198906},
  };
  const Eigen::MatrixXd identity = Eigen::MatrixXd::Identity(3, 3);
  for (const auto& ref : references) {
    for (bool cholesky : {false, true}) {
      var eta = ref.eta;
      var lp = cholesky ? stan::math::lkj_corr_cholesky_lpdf(identity, eta)
                        : stan::math::lkj_corr_lpdf(identity, eta);
      lp.grad();
      const double eta_d_eta = ref.eta * ref.d_eta;
      EXPECT_NEAR(lp.val(), ref.value,
                  1e-12 * std::max(1.0, std::fabs(ref.value)));
      EXPECT_NEAR(ref.eta * eta.adj(), eta_d_eta,
                  1e-11 * std::max(1.0, std::fabs(eta_d_eta)));
      stan::math::recover_memory();
    }
  }
}
