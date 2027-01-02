#include <stan/math/mix.hpp>
#include <test/unit/math/test_ad.hpp>
#include <array>
#include <cmath>
#include <string>
#include <vector>

TEST_F(AgradRev, mathMixScalFun_gamma_cdf) {
  auto f = [](const auto& y, const auto& alpha, const auto& beta) {
    return stan::math::gamma_cdf(y, alpha, beta);
  };
  stan::test::expect_ad(f, 4.0, 2.0, 1.5);
  stan::test::expect_ad(f, 1.0, 4.0, 1.5);
}

TEST_F(AgradRev, mathMixScalFun_gamma_lcdf_small_probability) {
  auto f = [](const auto& y, const auto& alpha, const auto& beta) {
    return stan::math::gamma_lcdf(y, alpha, beta);
  };
  stan::test::expect_ad(f, 30.0, 300.0, 1.0);
}

TEST_F(AgradRev, mathMixScalFun_gamma_lccdf) {
  auto f = [](const auto& y, const auto& alpha, const auto& beta) {
    return stan::math::gamma_lccdf(y, alpha, beta);
  };
  stan::test::expect_ad(f, 4.0, 2.0, 1.5);
  stan::test::expect_ad(f, 1.0, 4.0, 1.5);
}

namespace {
// Rows are alpha, y, and the first and second derivative in alpha.
template <typename F>
void expect_alpha_derivatives(const F& f,
                              const std::vector<std::array<double, 4>>& rows) {
  using stan::math::fvar;
  using stan::math::var;
  for (const auto& [alpha, y, d_alpha, d2_alpha] : rows) {
    SCOPED_TRACE("alpha = " + std::to_string(alpha));
    const double tol = 1e-11 * std::fabs(d_alpha);
    // the accuracy of trigamma limits the second derivative
    const double tol2 = 5e-8 * std::fabs(d2_alpha);

    var alpha_v = alpha;
    fvar<var> res_fv = f(y, fvar<var>(alpha_v, 1.0));
    EXPECT_NEAR(d_alpha, res_fv.d_.val(), tol);
    res_fv.d_.grad();
    EXPECT_NEAR(d2_alpha, alpha_v.adj(), tol2);

    fvar<fvar<double>> alpha_ffd(fvar<double>(alpha, 1.0), 1.0);
    fvar<fvar<double>> res_ffd = f(y, alpha_ffd);
    EXPECT_NEAR(d_alpha, res_ffd.d_.val_, tol);
    EXPECT_NEAR(d2_alpha, res_ffd.d_.d_, tol2);
    stan::math::recover_memory();
  }
}
}  // namespace

// References from mpmath at 60 digits.
TEST_F(AgradRev, mathMixScalFun_gamma_lcdf_alpha_derivatives) {
  expect_alpha_derivatives(
      [](double y, const auto& alpha) {
        return stan::math::gamma_lcdf(y, alpha, 1.0);
      },
      {{200, 200, -0.0554005656619813177, -0.00306910716239592533},
       {300, 30, -2.30461817879272148, -0.0033252111480293545}});
}

TEST_F(AgradRev, mathMixScalFun_gamma_lccdf_alpha_derivatives) {
  expect_alpha_derivatives(
      [](double y, const auto& alpha) {
        return stan::math::gamma_lccdf(y, alpha, 1.0);
      },
      {{5, 6.5, 0.587672621595425726, -0.190551995586934363},
       {200, 200, 0.0575243255733972421, -0.00330916797410373469},
       {10, 1000, 4.65701073706191794, -0.105165321583558429}});
}

TEST_F(AgradRev, mathMixScalFun_gamma_lcdf_infinite_y) {
  using stan::math::fvar;
  using stan::math::var;
  auto second_derivative = [](const std::vector<double>& y) {
    var beta = 2.3;
    stan::math::gamma_lcdf(y, 1.1, fvar<var>(beta, 1.0)).d_.grad();
    return beta.adj();
  };
  EXPECT_FLOAT_EQ(second_derivative({0.8}),
                  second_derivative({stan::math::INFTY, 0.8}));
}
