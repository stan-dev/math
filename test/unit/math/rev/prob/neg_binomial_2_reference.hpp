#ifndef TEST_UNIT_MATH_REV_PROB_NEG_BINOMIAL_2_REFERENCE_HPP
#define TEST_UNIT_MATH_REV_PROB_NEG_BINOMIAL_2_REFERENCE_HPP

#include <gtest/gtest.h>
#include <algorithm>
#include <cmath>
#include <vector>

// Values and partials from mpmath at 90 digits.
// phi * d/dphi is below 1 at large phi, so its check is absolute (1e-11).

namespace neg_binomial_2_reference_internal {

struct Reference {
  int n;
  double location;
  double phi;
  double value;
  double d_location;
  double d_phi;
};

struct GlmReference {
  std::vector<int> y;
  std::vector<double> x;
  double alpha;
  double beta;
  double phi;
  double value;
  double d_alpha;
  double d_beta;
  double d_phi;
};

inline void expect_near_reference(double actual, double reference,
                                  double tolerance, double phi) {
  EXPECT_NEAR(actual, reference,
              tolerance * std::max(1.0, std::fabs(reference)))
      << "phi = " << phi;
}

inline void expect_reference(const Reference& ref, double lp,
                             double location_adj, double phi_adj) {
  expect_near_reference(lp, ref.value, 1e-12, ref.phi);
  expect_near_reference(location_adj, ref.d_location, 1e-11, ref.phi);
  expect_near_reference(ref.phi * phi_adj, ref.phi * ref.d_phi, 1e-11, ref.phi);
}

inline void expect_reference(const GlmReference& ref, double lp,
                             double alpha_adj, double beta_adj,
                             double phi_adj) {
  expect_near_reference(lp, ref.value, 1e-12, ref.phi);
  expect_near_reference(alpha_adj, ref.d_alpha, 1e-11, ref.phi);
  expect_near_reference(beta_adj, ref.d_beta, 1e-11, ref.phi);
  expect_near_reference(ref.phi * phi_adj, ref.phi * ref.d_phi, 1e-11, ref.phi);
}

// clang-format off
// NOLINTBEGIN(whitespace/line_length)

// neg_binomial_2_lpmf: n, mu, phi, value, d/dmu, d/dphi
const std::vector<Reference> neg_binomial_2_references = {
    {57, 0x1.8000000000000p+1, 0x1.2a05f20000000p+33, -1.1677494780996510e+2, 1.7999999994600000e+1, -1.4294999940379000e-17},
    {5, 0x1.9000000000000p+5, 0x1.2a05f20000000p+33, -3.5227376614641316e+1, -8.9999999550000002e-1, -1.0099999929136667e-17},
    {1, 0x1.8000000000000p+1, 0x1.2a05f20000000p+33, -1.9013877111818903, -6.6666666646666667e-1, -1.4999999991000000e-20},
    {1000, 0x1.f400000000000p+9, 0x1.5798ee2308c3ap-27, -2.5328436211374154e+1, 0.0, 9.9999982156034819e+7},
    {1, 0x1.0000000000000p+0, 0x1.70ef54646d497p-57, -3.9143946580898777e+1, 0.0, 9.9999999999999954e+16},
};
// neg_binomial_2_log_lpmf: n, eta, phi, value, d/deta, d/dphi
const std::vector<Reference> neg_binomial_2_log_references = {
    {3, 0x1.193ea7aad030bp+0, 0x1.c6bf526340000p+49, -1.4959226032237274, -2.7213891705004510e-16, 1.4999999999999960e-30},
    {5, 0x1.f4bd2b7ac1bafp+1, 0x1.c6bf526340000p+49, -3.5227376715640301e+1, -4.4999999999997745e+1, -1.0099999999999289e-27},
    {2, -0x1.6d3c324e13f50p-2, 0x1.37807ed5e8000p+50, -2.1064970684374103, 1.2999999999999994, 8.2582982577654707e-32},
    {1000, 0x1.ba18a998fffa0p+2, 0x1.5798ee2308c3ap-27, -2.5328436211374154e+1, 2.3695155268308091e-24, 9.9999982156034819e+7},
    {1, 0x0.0p+0, 0x1.70ef54646d497p-57, -3.9143946580898777e+1, 0.0, 9.9999999999999954e+16},
    {3, 0x1.193ea7aad030bp+0, 0x1.2a05f20000000p+33, -1.4959226033737259, -2.7213891696840424e-16, 1.4999999996e-20},
    {5, 0x1.f4bd2b7ac1bafp+1, 0x1.2a05f20000000p+33, -3.5227376614641312e+1, -4.4999999774999996e+1, -1.0099999929136665e-17},
    {57, 0x1.193ea7aad030bp+0, 0x1.d1a94a2000000p+39, -1.1677494795148559e+2, 5.3999999999838e+1, -1.429499999940379e-21},
};
// neg_binomial_2_log_glm_lpmf: y, x, alpha, beta, phi, value, d/dalpha, d/dbeta, d/dphi
const std::vector<GlmReference> neg_binomial_2_log_glm_references = {
    {{0}, {0x1.0000000000000p-1}, 0x1.0000000000000p+0, 0x1.8000000000000p-1, 0x1.c6bf526340000p+49, -3.9550767229205693, -3.9550767229205615, -1.9775383614602807, -7.8213159420940446e-30},
    {{5}, {0x1.0000000000000p-1}, 0x1.0000000000000p+0, 0x1.8000000000000p-1, 0x1.c6bf526340000p+49, -1.8675684657026251, 1.0449232770794187, 5.2246163853970937e-1, 1.9540676725087929e-30},
    {{0}, {0x1.0000000000000p-1}, -0x1.999999999999ap-3, 0x1.8000000000000p-1, 0x1.37807ed5e8000p+50, -1.1912462166123576, -1.1912462166123571, -5.9562310830617854e-1, -3.7803493755481261e-31},
    {{3}, {0x1.0000000000000p+0}, 0x0.0p+0, 0x1.6800000000000p+9, 0x1.8000000000000p+0, -1.0786090429985881e+3, -1.5000000000000000, -1.5000000000000000, -7.1724215393951088e+2},
    {{5}, {0x1.0000000000000p+0}, 0x0.0p+0, 0x1.6280000000000p+9, 0x1.8000000000000p+0, -1.0618959497831274e+3, -1.5000000000000000, -1.5000000000000000, -7.0583811353547048e+2},
    {{1}, {0x1.0000000000000p+0}, 0x0.0p+0, 0x0.0p+0, 0x1.70ef54646d497p-57, -3.9143946580898777e+1, 0.0, 0.0, 9.9999999999999954e+16},
    {{1000}, {0x1.0000000000000p+0}, 0x0.0p+0, 0x1.ba18a998fffa0p+2, 0x1.5798ee2308c3ap-27, -2.5328436211374154e+1, 2.3695155268308091e-24, 2.3695155268308091e-24, 9.9999982156034819e+7},
    {{2, 4, 3, 5, 6}, {0x1.0000000000000p-1, -0x1.0000000000000p-2, 0x1.4000000000000p+0, 0x0.0p+0, 0x1.0000000000000p+1}, 0x1.0000000000000p+0, 0x1.8000000000000p-1, 0x1.c6bf526340000p+49, -1.3267966555421410e+1, -8.0507631204932393, -1.8705862362560038e+1, -2.2918189242185528e-29},
    {{0, 1, 5, 3, 57}, {0x1.0000000000000p-1, -0x1.0000000000000p-2, 0x1.4000000000000p+0, 0x0.0p+0, 0x1.0000000000000p+1}, 0x1.0000000000000p+0, 0x1.8000000000000p-1, 0x1.c6bf526340000p+49, -5.5025862739499810e+1, 3.7949236879506146e+1, 8.5544137637438705e+1, -9.8183556706826074e-28},
    {{2, 4, 3, 5, 6}, {0x1.0000000000000p-1, -0x1.0000000000000p-2, 0x1.4000000000000p+0, 0x0.0p+0, 0x1.0000000000000p+1}, 0x1.0000000000000p+0, 0x1.8000000000000p-1, 0x1.d1a94a2000000p+39, -1.3267966555398514e+1, -8.0507631203930684, -1.8705862362370543e+1, -2.2918189241713975e-23},
};
// NOLINTEND
// clang-format on

}  // namespace neg_binomial_2_reference_internal

#endif
