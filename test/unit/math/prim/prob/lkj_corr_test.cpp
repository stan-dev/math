#include <stan/math/prim.hpp>
#include <gtest/gtest.h>
#include <boost/random/mersenne_twister.hpp>
#include <boost/math/distributions.hpp>
#include <algorithm>
#include <cmath>
#include <vector>

TEST(ProbDistributionsLkjCorr, testIdentity) {
  boost::random::mt19937 rng;
  unsigned int K = 4;
  Eigen::MatrixXd Sigma(K, K);
  Sigma.setZero();
  Sigma.diagonal().setOnes();
  double eta = stan::math::uniform_rng(0, 2, rng);
  double f = stan::math::do_lkj_constant(eta, K);
  EXPECT_FLOAT_EQ(f, stan::math::lkj_corr_lpdf(Sigma, eta));
  eta = 1.0;
  f = stan::math::do_lkj_constant(eta, K);
  EXPECT_FLOAT_EQ(f, stan::math::lkj_corr_lpdf(Sigma, eta));
}

TEST(ProbDistributionsLkjCorr, testHalf) {
  boost::random::mt19937 rng;
  unsigned int K = 4;
  Eigen::MatrixXd Sigma(K, K);
  Sigma.setConstant(0.5);
  Sigma.diagonal().setOnes();
  double eta = stan::math::uniform_rng(0, 2, rng);
  double f = stan::math::do_lkj_constant(eta, K);
  EXPECT_FLOAT_EQ(f + (eta - 1.0) * log(0.3125),
                  stan::math::lkj_corr_lpdf(Sigma, eta));
  eta = 1.0;
  f = stan::math::do_lkj_constant(eta, K);
  EXPECT_FLOAT_EQ(f, stan::math::lkj_corr_lpdf(Sigma, eta));
}

TEST(ProbDistributionsLkjCorr, Sigma) {
  boost::random::mt19937 rng;
  unsigned int K = 4;
  Eigen::MatrixXd Sigma(K, K);
  Sigma.setZero();
  Sigma.diagonal().setOnes();
  double eta = stan::math::uniform_rng(0, 2, rng);
  EXPECT_NO_THROW(stan::math::lkj_corr_lpdf(Sigma, eta));

  EXPECT_THROW(stan::math::lkj_corr_lpdf(Sigma, -eta), std::domain_error);

  Sigma = Sigma * -1.0;
  EXPECT_THROW(stan::math::lkj_corr_lpdf(Sigma, eta), std::domain_error);
  Sigma = Sigma * (0.0 / 0.0);
  EXPECT_THROW(stan::math::lkj_corr_lpdf(Sigma, eta), std::domain_error);

  Sigma.setConstant(0.5);
  Sigma.diagonal().setOnes();
  EXPECT_THROW(stan::math::lkj_corr_cholesky_lpdf(Sigma, eta),
               std::domain_error);
}

TEST(ProbDistributionsLKJCorr, error_check) {
  boost::random::mt19937 rng;
  EXPECT_NO_THROW(stan::math::lkj_corr_cholesky_rng(5, 1.0, rng));
  EXPECT_NO_THROW(stan::math::lkj_corr_rng(5, 1.0, rng));

  EXPECT_THROW(stan::math::lkj_corr_cholesky_rng(5, -1.0, rng),
               std::domain_error);
  EXPECT_THROW(stan::math::lkj_corr_rng(5, -1.0, rng), std::domain_error);
}

TEST(ProbDistributionsLKJCorr, chiSquareGoodnessFitTest) {
  boost::random::mt19937 rng;
  int N = 10000;
  int K = stan::math::round(2 * std::pow(N, 0.4));
  boost::math::beta_distribution<> dist(2.5, 2.5);
  boost::math::chi_squared mydist(K - 1);

  double loc[K - 1];
  for (int i = 1; i < K; i++)
    loc[i - 1] = quantile(dist, i * std::pow(K, -1.0));

  int count = 0;
  int bin[K];
  double expect[K];
  for (int i = 0; i < K; i++) {
    bin[i] = 0;
    expect[i] = N / K;
  }

  while (count < N) {
    double a = 0.5 * (1.0 + stan::math::lkj_corr_rng(5, 1.0, rng)(3, 4));
    int i = 0;
    while (i < K - 1 && a > loc[i])
      ++i;
    ++bin[i];
    count++;
  }

  double chi = 0;

  for (int j = 0; j < K; j++)
    chi += ((bin[j] - expect[j]) * (bin[j] - expect[j]) / expect[j]);

  EXPECT_TRUE(chi < quantile(complement(mydist, 1e-6)));
}

TEST(ProbDistributionsLkjCorrCholesky, testIdentity) {
  boost::random::mt19937 rng;
  unsigned int K = 4;
  Eigen::MatrixXd Sigma(K, K);
  Sigma.setZero();
  Sigma.diagonal().setOnes();
  double eta = stan::math::uniform_rng(0, 2, rng);
  double f = stan::math::do_lkj_constant(eta, K);
  EXPECT_FLOAT_EQ(f, stan::math::lkj_corr_cholesky_lpdf(Sigma, eta));
  eta = 1.0;
  f = stan::math::do_lkj_constant(eta, K);
  EXPECT_FLOAT_EQ(f, stan::math::lkj_corr_cholesky_lpdf(Sigma, eta));
}

TEST(ProbDistributionsLkjCorrCholesky, testHalf) {
  boost::random::mt19937 rng;
  unsigned int K = 4;
  Eigen::MatrixXd Sigma(K, K);
  Sigma.setConstant(0.5);
  Sigma.diagonal().setOnes();
  Eigen::MatrixXd L = Sigma.llt().matrixL();
  double eta = stan::math::uniform_rng(0, 2, rng);
  double f = stan::math::do_lkj_constant(eta, K);
  EXPECT_FLOAT_EQ(stan::math::lkj_corr_lpdf(Sigma, eta) - 0.4904146,
                  stan::math::lkj_corr_cholesky_lpdf(L, eta));
  eta = 1.0;
  f = stan::math::do_lkj_constant(eta, K);
  EXPECT_FLOAT_EQ(f - 0.4904146, stan::math::lkj_corr_cholesky_lpdf(L, eta));
}

TEST(ProbDistributionsLkjCorr, constant_reference_values) {
  // mpmath: K, eta and the log normalizing constant
  struct Reference {
    unsigned int K;
    double eta;
    double value;
  };
  const std::vector<Reference> references = {
      {1, 1.0, 0.0},
      {1, 2.5, 0.0},
      {2, 1.0, -0.69314718055994531},
      {2, 2.5, -0.16390063283767394},
      {4, 1.0, -2.4593588084941978},
      {4, 2.5, -0.23771490324397421},
      {10, 1.0, 0.38233199079380641},
      {10, 2.5, 9.4466171824231197},
  };
  for (const auto& ref : references) {
    EXPECT_NEAR(stan::math::do_lkj_constant(ref.eta, ref.K), ref.value,
                1e-14 * std::max(1.0, std::fabs(ref.value)))
        << "K = " << ref.K << ", eta = " << ref.eta;
  }
}
