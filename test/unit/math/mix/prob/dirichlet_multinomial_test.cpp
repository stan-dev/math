#include <test/unit/math/test_ad.hpp>
#include <cmath>
#include <vector>

TEST(ProbDistributionsDirichletMultinomial, dirichlet_multinomial) {
  // bind integer vector arg because can't autodiff through
  auto f = [](const std::vector<int>& y) {
    return [=](const auto& alpha) {
      auto lp = stan::math::dirichlet_multinomial_lpmf(y, alpha);
      return lp;
    };
  };

  std::vector<int> y1 = {1, 2, 3, 4};
  std::vector<int> y2 = {30, 75, 409, 34};
  // test if zero counts are handled correctly
  std::vector<int> y3 = {0, 5, 0, 10};

  Eigen::VectorXd alpha1(4);
  alpha1 << 1.0, 2.0, 3.0, 4.0;

  Eigen::VectorXd alpha2(4);
  alpha2 << 1.0, 0.5, 0.1, 1.4;

  // make sure that test cases don't throw exceptions, because expect_ad accepts
  // exceptions, as long as they are thrown consistently

  EXPECT_NO_THROW(f(y1)(alpha1));
  EXPECT_NO_THROW(f(y1)(alpha2));
  EXPECT_NO_THROW(f(y2)(alpha1));
  EXPECT_NO_THROW(f(y2)(alpha2));
  EXPECT_NO_THROW(f(y3)(alpha1));

  stan::test::expect_ad(f(y1), alpha1);
  stan::test::expect_ad(f(y1), alpha2);
  stan::test::expect_ad(f(y2), alpha1);
  stan::test::expect_ad(f(y2), alpha2);
  stan::test::expect_ad(f(y3), alpha1);
}

TEST(ProbDistributionsDirichletMultinomial, reference_values) {
  // mpmath at 90 digits; the partials are compared as alpha * d/dalpha
  using stan::math::var;
  struct Reference {
    std::vector<int> ns;
    double value;
    std::vector<double> d_alpha;
  };
  const std::vector<double> alpha{0x1.6bcc41e900000p+47, 0x1.10d9316ec0000p+48,
                                  0x1.c6bf526340000p+48};
  const std::vector<Reference> references = {
      {{0, 1, 0},
       -1.2039728043259360,
       {-1.0000000000000000e-15, 2.3333333333333333e-15,
        -1.0000000000000000e-15}},
      {{1, 2, 2},
       -2.0024805005437123,
       {9.9999999999999700e-30, 1.6666666666666656e-15,
        -9.9999999999999400e-16}},
      {{5, 0, 0},
       -8.0471895621704619,
       {1.9999999999999760e-14, -4.9999999999999900e-15,
        -4.9999999999999900e-15}},
  };
  for (const auto& ref : references) {
    Eigen::Matrix<var, Eigen::Dynamic, 1> alpha_var(3);
    alpha_var << alpha[0], alpha[1], alpha[2];
    var lp = stan::math::dirichlet_multinomial_lpmf(ref.ns, alpha_var);
    lp.grad();
    EXPECT_NEAR(lp.val(), ref.value, 1e-12 * std::fabs(ref.value));
    for (int i = 0; i < 3; ++i) {
      EXPECT_NEAR(alpha[i] * alpha_var(i).adj(), alpha[i] * ref.d_alpha[i],
                  1e-11);
    }
    stan::math::recover_memory();
  }
}
