#include <stan/math/rev.hpp>
#include <test/unit/math/rev/util.hpp>
#include <gtest/gtest.h>
#include <algorithm>
#include <cmath>
#include <type_traits>
#include <vector>

TEST_F(AgradRev, ProbDistributionsBetaNegBinomial_reference_values) {
  // mpmath at 90 digits: n, r, alpha, beta, value, d/dr, d/dalpha, d/dbeta
  using stan::math::var;
  struct Reference {
    int n;
    double r;
    double alpha;
    double beta;
    double value;
    double d_r;
    double d_alpha;
    double d_beta;
  };
  // clang-format off
  // NOLINTBEGIN(whitespace/line_length)

  const std::vector<Reference> references = {
      {5, 0x1.4000000000000p+2, 0x1.c6bf526340000p+49, 0x1.c6bf526340000p+50, -2.6841050769298924, -3.5297736803318772e-1, 1.6666666666666617e-15, -8.3333333333333083e-16},
      {10, 0x1.4000000000000p+2, 0x1.c6bf526340000p+49, 0x1.c6bf526340000p+50, -2.6389577451069742, 6.9616704560883204e-2, 1.6666666666666591e-30, 4.1666666666666470e-31},
      {1, 0x1.4000000000000p+2, 0x1.c6bf526340000p+49, 0x1.c6bf526340000p+50, -4.2890886390146075, -8.9861228866810702e-1, 2.9999999999999917e-15, -1.4999999999999983e-15},
      {0, 0x1.9000000000000p+6, 0x1.9000000000000p+6, 0x1.9000000000000p+6, -5.2468933188272313e+1, -4.0629959884472565e-1, 2.8935383163709856e-1, -4.0629959884472565e-1},
      {57, 0x1.d1a94a2000000p+39, 0x1.b48eb57e00000p+44, 0x1.f400000000000p+10, -3.6707346462971756, -9.3548387090730073e-12, 3.1182795696854827e-13, -0.0046814640087936138},
      {5, 1000000000000000.0, 2.5, 3.25, -104.85909687159605, -3.2499999999999595e-15, 0.95657373042268514, -31.847652373544443},
      {4, 3.5, 2.25, 1000000000000000.0, -113.48853625639383, -32.035445180241914, 1.0871839044441945, -3.4999999999999647e-15},
      {9, 25.0, 3.5, 10000000000.0, -493.16015994232174, -19.380753241075744, 2.2291010005334265, -2.49999999356e-9},
      {7, 1000.0, 300.0, 500.0, -503.67960216232039, -0.32243259403878503, 0.65246003079492914, -0.8012432448797569},
      {7, 300.0, 400.0, 600.0, -198.30117377075725, -0.60163791326395431, 0.29229993926417877, -0.2562431624661241},
      {7, 900.0, 400.0, 500.0, -415.31496725716612, -0.32165970858798753, 0.48221339401308739, -0.68339073745126174},
  };
  // NOLINTEND
  // clang-format on

  // partials are compared as x * d/dx
  auto expect_partial = [](double x, double actual, double reference) {
    EXPECT_NEAR(x * actual, x * reference,
                1e-11 * std::max(1.0, std::fabs(x * reference)));
  };
  for (const auto& ref : references) {
    var r = ref.r;
    var alpha = ref.alpha;
    var beta = ref.beta;
    var lp = stan::math::beta_neg_binomial_lpmf(ref.n, r, alpha, beta);
    lp.grad();
    EXPECT_NEAR(lp.val(), ref.value,
                1e-12 * std::max(1.0, std::fabs(ref.value)));
    expect_partial(ref.r, r.adj(), ref.d_r);
    expect_partial(ref.alpha, alpha.adj(), ref.d_alpha);
    expect_partial(ref.beta, beta.adj(), ref.d_beta);

    var lp_propto
        = stan::math::beta_neg_binomial_lpmf<true>(ref.n, r, alpha, beta);
    EXPECT_NEAR(lp.val() - lp_propto.val(), -std::lgamma(ref.n + 1.0), 1e-12);
    stan::math::recover_memory();
  }
}

TEST_F(AgradRev,
       ProbDistributionsBetaNegBinomial_vector_matches_sum_of_scalars) {
  using stan::scalar_seq_view;
  using stan::math::var;
  using vector_v = Eigen::Matrix<var, Eigen::Dynamic, 1>;
  const std::vector<int> n{3, 50, 0};
  auto expect_match = [&](const auto& r, const auto& alpha, const auto& beta) {
    const scalar_seq_view<std::decay_t<decltype(r)>> r_vec(r);
    const scalar_seq_view<std::decay_t<decltype(alpha)>> alpha_vec(alpha);
    const scalar_seq_view<std::decay_t<decltype(beta)>> beta_vec(beta);
    var lp = stan::math::beta_neg_binomial_lpmf(n, r, alpha, beta);
    lp.grad();
    std::vector<double> adj;
    for (int i = 0; i < 3; ++i) {
      adj.push_back(r_vec[i].adj());
      adj.push_back(alpha_vec[i].adj());
      adj.push_back(beta_vec[i].adj());
    }
    stan::math::set_zero_all_adjoints();
    var lp_sum = 0;
    for (int i = 0; i < 3; ++i) {
      lp_sum += stan::math::beta_neg_binomial_lpmf(n[i], r_vec[i], alpha_vec[i],
                                                   beta_vec[i]);
    }
    lp_sum.grad();
    EXPECT_NEAR(lp.val(), lp_sum.val(), 1e-13 * std::fabs(lp_sum.val()));
    for (int i = 0; i < 3; ++i) {
      EXPECT_NEAR(adj[3 * i], r_vec[i].adj(), 1e-13);
      EXPECT_NEAR(adj[3 * i + 1], alpha_vec[i].adj(), 1e-13);
      EXPECT_NEAR(adj[3 * i + 2], beta_vec[i].adj(), 1e-13);
    }
    stan::math::recover_memory();
  };
  expect_match(var(1500.0), var(2000.0), var(3000.0));
  // the shapes cross the switch to log_rising_factorial_ratio at 1000
  vector_v r(3);
  r << 50.0, 1500.0, 300.0;
  vector_v alpha(3);
  alpha << 300.0, 2000.0, 400.0;
  vector_v beta(3);
  beta << 400.0, 3000.0, 700.0;
  expect_match(r, alpha, beta);
}
