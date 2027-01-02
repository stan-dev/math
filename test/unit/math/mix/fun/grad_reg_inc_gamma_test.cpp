#include <stan/math/mix.hpp>
#include <gtest/gtest.h>
#include <test/unit/math/rev/fun/util.hpp>
#include <cmath>
#include <string>
#include <vector>

TEST(ProbInternalMath, gradRegIncGamma_typical) {
  double a = 0.5;
  double b = 1.0;
  double g = 1.77245;
  double dig = -1.96351;

  // reference from mpmath at 80 digits
  EXPECT_FLOAT_EQ(0.38983726432851057,
                  stan::math::grad_reg_inc_gamma(a, b, g, dig));
}

TEST(ProbInternalMath, gradRegIncGamma_infLoopInVersion2_0_1) {
  double a = 8.01006;
  double b = 2.47579e+215;
  double g = 5143.28;
  double dig = 2.01698;

  EXPECT_FLOAT_EQ(0, stan::math::grad_reg_inc_gamma(a, b, g, dig));
}

TEST(ProbInternalMath, gradRegIncGamma_largeZ) {
  double a = 3;
  double z = 48;
  double g = 2.0;
  double dig = 0.9227843;

  EXPECT_FLOAT_EQ(5.08294581508e-18,
                  stan::math::grad_reg_inc_gamma(a, z, g, dig));
}

TEST(ProbInternalMath, gradRegIncGamma_fd) {
  using stan::math::fvar;

  fvar<double> a = 0.5;
  fvar<double> b = 1.0;
  fvar<double> g = 1.77245;
  fvar<double> dig = -1.96351;

  EXPECT_FLOAT_EQ(0.38983726432851057,
                  stan::math::grad_reg_inc_gamma(a, b, g, dig).val());
}
TEST(ProbInternalMath, gradRegIncGamma_ffd) {
  using stan::math::fvar;

  fvar<fvar<double>> a = 0.5;
  fvar<fvar<double>> b = 1.0;
  fvar<fvar<double>> g = 1.77245;
  fvar<fvar<double>> dig = -1.96351;

  EXPECT_FLOAT_EQ(0.38983726432851057,
                  stan::math::grad_reg_inc_gamma(a, b, g, dig).val_.val_);
}

TEST(ProbInternalMath, gradRegIncGamma_fv) {
  using stan::math::digamma;
  using stan::math::fvar;
  using stan::math::var;

  fvar<var> a = 0.5;
  fvar<var> b = 1.0;
  fvar<var> g = 1.77245;
  fvar<var> dig = digamma(a);

  EXPECT_FLOAT_EQ(0.38983726432851057,
                  stan::math::grad_reg_inc_gamma(a, b, g, dig).val_.val());
}

TEST(ProbInternalMath, gradRegIncGamma_fv_1stderiv) {
  using stan::math::digamma;
  using stan::math::fvar;
  using stan::math::tgamma;
  using stan::math::var;

  fvar<var> a = 0.5;
  a.d_ = 1.0;
  fvar<var> b = 1.0;
  fvar<var> g = tgamma(a);
  fvar<var> dig = digamma(a);
  a.d_ = 1.0;

  fvar<var> z = stan::math::grad_reg_inc_gamma(a, b, g, dig);

  std::vector<stan::math::var> y1{a.val_};
  std::vector<double> grad1;
  z.val_.grad(y1, grad1);
  EXPECT_NEAR(0.2134999674954450667, grad1[0], 1e-6);
}

TEST(ProbInternalMath, gradRegIncGamma_fv_2ndderiv) {
  using stan::math::digamma;
  using stan::math::fvar;
  using stan::math::tgamma;
  using stan::math::var;

  fvar<var> a = 0.5;
  a.d_ = 1.0;
  fvar<var> b = 1.0;
  fvar<var> g = tgamma(a);
  fvar<var> dig = digamma(a);
  a.d_ = 1.0;

  fvar<var> z = stan::math::grad_reg_inc_gamma(a, b, g, dig);

  std::vector<stan::math::var> y1{a.val_};
  std::vector<double> grad1;
  z.d_.grad(y1, grad1);
  EXPECT_NEAR(-0.546236927878295422, grad1[0], 1e-6);
}

namespace {
template <typename T>
double grad_reg_inc_gamma_as(double a) {
  T a_t = a;
  return stan::math::value_of_rec(stan::math::grad_reg_inc_gamma(
      a_t, a_t, stan::math::tgamma(a_t), stan::math::digamma(a_t)));
}
}  // namespace

TEST(ProbInternalMath, gradRegIncGamma_same_value_in_all_types) {
  using stan::math::fvar;
  using stan::math::var;
  for (double a : {5.0, 100.0, 180.0}) {
    SCOPED_TRACE("a = " + std::to_string(a));
    const double expected = grad_reg_inc_gamma_as<double>(a);
    const double tol = 1e-12 * std::fabs(expected);
    ASSERT_TRUE(std::isfinite(expected));
    EXPECT_NEAR(expected, grad_reg_inc_gamma_as<var>(a), tol);
    EXPECT_NEAR(expected, grad_reg_inc_gamma_as<fvar<double>>(a), tol);
    EXPECT_NEAR(expected, grad_reg_inc_gamma_as<fvar<var>>(a), tol);
    EXPECT_NEAR(expected, grad_reg_inc_gamma_as<fvar<fvar<double>>>(a), tol);
  }
  stan::math::recover_memory();
}

// References from mpmath at 60 digits for a = 5, z = 8.
TEST(ProbInternalMath, log_gamma_tail_fvar) {
  using stan::math::fvar;
  const double z = 8.0;
  const auto tail = stan::math::internal::log_gamma_tail<true, true, true>(
      "f", "a", fvar<double>(5.0, 1.0), z, std::log(z));
  EXPECT_NEAR(-2.3062678611973004, tail[0].val_, 1e-12);
  EXPECT_NEAR(0.74457734004686879, tail[0].d_, 1e-12);
  EXPECT_NEAR(-0.20101813393695594, tail[1].d_, 1e-8);
  EXPECT_NEAR(-0.17125346679883333, tail[2].d_, 1e-12);
}
