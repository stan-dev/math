#include <stan/math/rev.hpp>
#include <test/unit/math/rev/util.hpp>
#include <test/unit/math/rev/prob/beta_binomial_lpmf_reference.hpp>
#include <gtest/gtest.h>
#include <algorithm>
#include <cmath>
#include <type_traits>
#include <vector>

TEST_F(AgradRev, ProbDistributionsBetaBinomial_reference_values) {
  using stan::math::var;
  for (const auto& ref : beta_binomial_reference_internal::references) {
    var alpha = ref.alpha;
    var beta = ref.beta;
    var lp = stan::math::beta_binomial_lpmf(ref.n, ref.N, alpha, beta);
    lp.grad();
    expect_reference(ref, lp.val(), alpha.adj(), beta.adj(), 1e-13);
    stan::math::recover_memory();
  }
}

TEST_F(AgradRev, ProbDistributionsBetaBinomial_log_concentration_gradient) {
  // alpha = beta = exp(lc) / 2; the gradient in lc decreases as 54 / exp(lc)
  using stan::math::var;
  const std::vector<double> lcs = {16.0, 18.0, 20.0, 26.0, 30.0, 32.0};
  const std::vector<double> grads = {
      6.0768267180691362e-6,  8.2241757434662373e-7,  1.1130227121763732e-7,
      2.7589080736553729e-10, 5.0531164031234141e-12, 6.8386493965016465e-13};
  for (size_t i = 0; i < lcs.size(); ++i) {
    var lc = lcs[i];
    var s = stan::math::exp(lc) / 2;
    var lp = stan::math::beta_binomial_lpmf(57, 117, s, s);
    lp.grad();
    EXPECT_NEAR(lc.adj(), grads[i], std::max(1e-6 * grads[i], 5e-14))
        << "lc = " << lcs[i];
    stan::math::recover_memory();
  }
}

TEST_F(AgradRev, ProbDistributionsBetaBinomial_vector_matches_sum_of_scalars) {
  using stan::scalar_seq_view;
  using stan::math::var;
  using vector_v = Eigen::Matrix<var, Eigen::Dynamic, 1>;
  const std::vector<int> n{3, 50, 0};
  const std::vector<int> N{20, 117, 9};
  auto expect_match = [&](const auto& alpha, const auto& beta) {
    const scalar_seq_view<std::decay_t<decltype(alpha)>> alpha_vec(alpha);
    const scalar_seq_view<std::decay_t<decltype(beta)>> beta_vec(beta);
    var lp = stan::math::beta_binomial_lpmf(n, N, alpha, beta);
    lp.grad();
    std::vector<double> adj;
    for (int i = 0; i < 3; ++i) {
      adj.push_back(alpha_vec[i].adj());
      adj.push_back(beta_vec[i].adj());
    }
    stan::math::set_zero_all_adjoints();
    var lp_sum = 0;
    for (int i = 0; i < 3; ++i) {
      lp_sum += stan::math::beta_binomial_lpmf(n[i], N[i], alpha_vec[i],
                                               beta_vec[i]);
    }
    lp_sum.grad();
    EXPECT_NEAR(lp.val(), lp_sum.val(), 1e-13 * std::fabs(lp_sum.val()));
    for (int i = 0; i < 3; ++i) {
      EXPECT_NEAR(adj[2 * i], alpha_vec[i].adj(), 1e-13);
      EXPECT_NEAR(adj[2 * i + 1], beta_vec[i].adj(), 1e-13);
    }
    stan::math::recover_memory();
  };
  expect_match(var(2000.0), var(3000.0));
  // the shapes cross the switch to log_rising_factorial_ratio at 1000
  vector_v alpha(3);
  alpha << 500.0, 2000.0, 5000.0;
  vector_v beta(3);
  beta << 1500.0, 1200.0, 800.0;
  expect_match(alpha, beta);
}
