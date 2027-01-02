#ifndef TEST_UNIT_MATH_REV_PROB_NEG_BINOMIAL_REFERENCE_HPP
#define TEST_UNIT_MATH_REV_PROB_NEG_BINOMIAL_REFERENCE_HPP

#include <gtest/gtest.h>
#include <algorithm>
#include <cmath>
#include <vector>

namespace neg_binomial_reference_internal {

struct Reference {
  int n;
  double alpha;
  double beta;
  double value;
  double d_alpha;
  double d_beta;
};

// From mpmath at 90 digits
// clang-format off
// NOLINTBEGIN(whitespace/line_length)

const std::vector<Reference> references = {
    {3, 0x1.c6bf526340000p+49, 0x1.2f2a36ecd5555p+48, -1.4959226032237274, 1.3124999999999966e-30, 5.6249999999999838e-31},
    {1, 0x1.c6bf526340000p+49, 0x1.2f2a36ecd5555p+48, -1.9013877113318889, -1.9999999999999957e-15, 5.9999999999999829e-15},
    {50, 0x1.c6bf526340000p+49, 0x1.2309ce5400000p+44, -2.8766166803657541, 2.4999999999998758e-29, 0.0},
    {1000, 0x1.5798ee2308c3ap-27, 0x1.5fd7fe1796495p-37, -2.5328436211374154e+1, 9.9999982156034819e+7, 8.1425591547374411e-14},
    {1, 0x1.70ef54646d497p-57, 0x1.70ef54646d497p-57, -3.9143946580898777e+1, 9.9999999999999954e+16, 0.0},
    {0, 0x1.2a05f20080000p+33, 0x1.999999999999ap-1, -8.1093021629742174e+9, -8.1093021621632877e-1, 6.9444444451388884e+9},
};
// NOLINTEND
// clang-format on

inline void expect_near_reference(double actual, double reference,
                                  double tolerance, double shape) {
  EXPECT_NEAR(actual, reference,
              tolerance * std::max(1.0, std::fabs(reference)))
      << "shape = " << shape;
}

// The partials are compared as x * d/dx; the check is absolute below 1
inline void expect_reference(const Reference& ref, double lp, double alpha_adj,
                             double beta_adj) {
  expect_near_reference(lp, ref.value, 1e-12, ref.alpha);
  expect_near_reference(ref.alpha * alpha_adj, ref.alpha * ref.d_alpha, 1e-11,
                        ref.alpha);
  expect_near_reference(ref.beta * beta_adj, ref.beta * ref.d_beta, 1e-11,
                        ref.alpha);
}

}  // namespace neg_binomial_reference_internal

#endif
