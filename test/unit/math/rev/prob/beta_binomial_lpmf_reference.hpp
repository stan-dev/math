#ifndef TEST_UNIT_MATH_REV_PROB_BETA_BINOMIAL_LPMF_REFERENCE_HPP
#define TEST_UNIT_MATH_REV_PROB_BETA_BINOMIAL_LPMF_REFERENCE_HPP

#include <gtest/gtest.h>
#include <algorithm>
#include <cmath>
#include <vector>

namespace beta_binomial_reference_internal {

struct Reference {
  int n;
  int N;
  double alpha;
  double beta;
  double value;
  double alpha_d_alpha;
  double beta_d_beta;
};

// From mpmath at 80 digits; the partials are alpha * d/dalpha, beta * d/dbeta
// clang-format off
// NOLINTBEGIN(whitespace/line_length)

const std::vector<Reference> references = {
    {57, 117, 0x1.1f43fcc4b662cp+45, 0x1.1f43fcc4b662cp+45, -2.6471538352642870, -1.4999999999974545, 1.4999999999981384},
    {400, 1000, 0x1.b48eb57e00000p+44, 0x1.977420dc00000p+42, -4.1354072540579752e+2, -4.1081081080252486e+2, 4.1081081078769344e+2},
    {0, 117, 0x1.6345785d8a000p+56, 0x1.0a741a4627800p+58, -3.3658802476858363e+1, -2.9249999999999996e+1, 2.9249999999999990e+1},
    {117, 117, 0x1.6345785d8a000p+56, 0x1.0a741a4627800p+58, -1.6219644025102715e+2, 8.7749999999999936e+1, -8.7749999999999987e+1},
    {3, 1000000, 0x1.e848000000000p+19, 0x1.bc16d674ec800p+59, -4.3238292143128877e+1, 2.9999960000050000, -2.9999989999970000},
    {0, 1000000, 0x1.03caccd133500p+59, 0x1.35c28f5c28f5cp+2, -2.8094819745857234e+7, -9.9999999999914529e+5, 5.9751970421184601e+1},
    {1000000, 1000000, 0x1.cfde000000000p+19, 0x1.e000000000000p+3, -1.0786783324715004e+1, 7.6922233997281191, -1.0786722596873199e+1},
    {5, 20, 0x1.4000000000000p+3, 0x1.9000000000000p+4, -1.8540068216786033, -3.4626330704764243e-1, 5.0911144710080701e-1},
    {5, 117, 0x1.c6bf526340000p+49, 0x1.35c28f5c28f5cp+2, -3.4143943462813216e+3, -1.1199999999999266e+2, 1.5906435196801570e+1},
    {30, 117, 0x1.4000000000000p+1, 0x1.6bcc41e900000p+46, -8.2341924150797106e+2, 6.9065498632679532, -2.9999999999966625e+1},
    {57, 117, 1000.0, 1050.0, -2.6365316172607047, -0.055421456520012388, 0.082423884932354687},
    {30, 117, 999.0, 100000000000000.0, -695.32188915951406, 29.572951279663422, -29.99999999880072},
    {30, 117, 1000.0, 100000000000000.0, -695.29230120232973, 29.573370130843829, -29.99999999879955},
    {0, 0, 0x1.6345785d8a000p+56, 0x1.0a741a4627800p+58, 0.0, 0.0, 0.0},
};
// NOLINTEND
// clang-format on

inline void expect_reference(const Reference& ref, double lp, double alpha_adj,
                             double beta_adj, double tolerance) {
  EXPECT_NEAR(lp, ref.value, tolerance * std::max(1.0, std::fabs(ref.value)))
      << "n = " << ref.n << ", alpha = " << ref.alpha;
  // the terms of the partials have a size of up to N
  const double tolerance_partial = 10 * tolerance * std::max(1.0, 1e-3 * ref.N);
  EXPECT_NEAR(ref.alpha * alpha_adj, ref.alpha_d_alpha,
              tolerance_partial * std::max(1.0, std::fabs(ref.alpha_d_alpha)))
      << "n = " << ref.n << ", alpha = " << ref.alpha;
  EXPECT_NEAR(ref.beta * beta_adj, ref.beta_d_beta,
              tolerance_partial * std::max(1.0, std::fabs(ref.beta_d_beta)))
      << "n = " << ref.n << ", alpha = " << ref.alpha;
}

}  // namespace beta_binomial_reference_internal

#endif
