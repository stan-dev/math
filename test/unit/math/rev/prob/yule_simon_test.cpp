#include <stan/math/rev.hpp>
#include <test/unit/math/rev/util.hpp>
#include <gtest/gtest.h>
#include <algorithm>
#include <cmath>
#include <vector>

// From mpmath at 90 digits; the partial is compared as alpha * d/dalpha.
// The lpmf test checks values and products below 1 by the absolute error.

namespace yule_simon_test_internal {
struct Reference {
  int n;
  double alpha;
  double value;
  double d_alpha;
};
}  // namespace yule_simon_test_internal

TEST_F(AgradRev, ProbDistributionsYuleSimon_lpmf_reference_values) {
  using stan::math::var;
  const std::vector<yule_simon_test_internal::Reference> references = {
      {1, 0x1.d1a94a2000000p+39, -9.9999999999950000e-13,
       9.9999999999900000e-25},
      {1, 0x1.74876e8000000p+36, -9.9999999999500000e-12,
       9.9999999999000000e-23},
      {1, 0x1.2a05f20000000p+33, -9.9999999995000000e-11,
       9.9999999990000000e-21},
      {7, 0x1.2309ce5400000p+43, -173.02238604152826, -5.9999999999972e-13},
  };
  for (const auto& ref : references) {
    var alpha = ref.alpha;
    var lp = stan::math::yule_simon_lpmf(ref.n, alpha);
    lp.grad();
    const double alpha_d_alpha = ref.alpha * ref.d_alpha;
    EXPECT_NEAR(lp.val(), ref.value,
                1e-12 * std::max(1.0, std::fabs(ref.value)));
    EXPECT_NEAR(ref.alpha * alpha.adj(), alpha_d_alpha,
                1e-11 * std::max(1.0, std::fabs(alpha_d_alpha)));
    EXPECT_NEAR(
        lp.val() - stan::math::yule_simon_lpmf<true>(ref.n, alpha).val(),
        std::lgamma(ref.n), 1e-12);
    stan::math::recover_memory();
  }
}

TEST_F(AgradRev, ProbDistributionsYuleSimon_lccdf_reference_values) {
  using stan::math::var;
  const std::vector<yule_simon_test_internal::Reference> references = {
      {2, 0x1.c6bf526340000p+49, -6.8384405609261428e+1,
       -1.9999999999999970e-15},
      {1, 0x1.c6bf526340000p+49, -3.4538776394910686e+1,
       -9.9999999999999900e-16},
      {5, 0x1.c6bf526340000p+49, -1.6790639023177140e+2,
       -4.9999999999999850e-15},
  };
  for (const auto& ref : references) {
    var alpha = ref.alpha;
    var lp = stan::math::yule_simon_lccdf(ref.n, alpha);
    lp.grad();
    const double alpha_d_alpha = ref.alpha * ref.d_alpha;
    EXPECT_NEAR(lp.val(), ref.value,
                1e-12 * std::max(1.0, std::fabs(ref.value)));
    EXPECT_NEAR(ref.alpha * alpha.adj(), alpha_d_alpha,
                1e-11 * std::max(1.0, std::fabs(alpha_d_alpha)));
    stan::math::recover_memory();
  }
}

TEST_F(AgradRev, ProbDistributionsYuleSimon_cdf_reference_values) {
  using stan::math::var;
  // The value is 1 to 1e-12, so the relative check of the gradient is the test
  const std::vector<yule_simon_test_internal::Reference> references = {
      {1, 0x1.d1a94a2000000p+39, 9.9999999999900002e-1, 9.9999999999799993e-25},
      {2, 0x1.7d78400000000p+26, 9.9999999999999978e-1, 3.9999998200000057e-24},
  };
  for (const auto& ref : references) {
    var alpha = ref.alpha;
    var lp = stan::math::yule_simon_cdf(ref.n, alpha);
    lp.grad();
    const double alpha_d_alpha = ref.alpha * ref.d_alpha;
    EXPECT_NEAR(lp.val(), ref.value, 1e-12 * std::fabs(ref.value));
    EXPECT_NEAR(ref.alpha * alpha.adj(), alpha_d_alpha,
                1e-11 * std::fabs(alpha_d_alpha));
    stan::math::recover_memory();
  }
}

TEST_F(AgradRev, ProbDistributionsYuleSimon_lcdf_reference_values) {
  using stan::math::var;
  // Relative tolerances: the value is log(1 - c) with a small c
  const std::vector<yule_simon_test_internal::Reference> references = {
      {1, 0x1.d1a94a2000000p+39, -9.9999999999949996e-13,
       9.9999999999900002e-25},
      {2, 0x1.7d78400000000p+26, -1.9999999400000015e-16,
       3.9999998200000064e-24},
  };
  for (const auto& ref : references) {
    var alpha = ref.alpha;
    var lp = stan::math::yule_simon_lcdf(ref.n, alpha);
    lp.grad();
    const double alpha_d_alpha = ref.alpha * ref.d_alpha;
    EXPECT_NEAR(lp.val(), ref.value, 1e-12 * std::fabs(ref.value));
    EXPECT_NEAR(ref.alpha * alpha.adj(), alpha_d_alpha,
                1e-11 * std::fabs(alpha_d_alpha));
    stan::math::recover_memory();
  }
}
