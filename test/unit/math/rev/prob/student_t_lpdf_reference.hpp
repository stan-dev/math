#ifndef TEST_UNIT_MATH_REV_PROB_STUDENT_T_LPDF_REFERENCE_HPP
#define TEST_UNIT_MATH_REV_PROB_STUDENT_T_LPDF_REFERENCE_HPP

#include <gtest/gtest.h>
#include <algorithm>
#include <cmath>
#include <vector>

namespace student_t_lpdf_reference_internal {

struct Reference {
  double y;
  double nu;
  double mu;
  double sigma;
  double value;
  double d_y;
  double d_nu;
  double d_mu;
  double d_sigma;
};

// From mpmath at 90 digits; the series for the nu terms starts at nu = 40
// clang-format off
// NOLINTBEGIN(whitespace/line_length)

const std::vector<Reference> references = {
    {0x1.0000000000000p+0, 0x1.6bcc41e900000p+46, 0x0.0p+0, 0x1.0000000000000p+0, -1.4189385332046777, -1.0000000000000000, 4.9999999999999833e-29, 1.0000000000000000, 2.6727647100921956e-51},
    {-0x1.cd1e504efb30cp+1, 0x1.7cc4b890abebfp+45, 0x1.64703afcf3380p-4, 0x1.c43477d4ae376p+3, -3.6014210338578538, 1.8475570774651872e-2, 1.0330563009181428e-28, -1.8475570774651872e-2, -6.5940664388226970e-2},
    {0x1.8000000000000p+1, 0x1.6bcc41e900000p+46, 0x0.0p+0, 0x1.0000000000000p+1, -2.7370857137646191, -7.4999999999999062e-1, 1.0937500000001266e-29, 7.4999999999999062e-1, 6.2499999999998594e-1},
    {1.5, 40.0, 0.0, 1.0, -2.0470483262799184, -1.4556213017751479, 8.6650796409514074e-5, 1.4556213017751479, 1.1834319526627219},
};
// NOLINTEND
// clang-format on

inline void expect_near_reference(double actual, double reference,
                                  double tolerance, double shape) {
  EXPECT_NEAR(actual, reference,
              tolerance * std::max(1.0, std::fabs(reference)))
      << "shape = " << shape;
}

// Partials in nu and sigma as x * d/dx; the check is absolute below 1
inline void expect_reference(const Reference& ref, double lp, double y_adj,
                             double nu_adj, double mu_adj, double sigma_adj) {
  expect_near_reference(lp, ref.value, 1e-12, ref.nu);
  expect_near_reference(y_adj, ref.d_y, 1e-11, ref.nu);
  expect_near_reference(ref.nu * nu_adj, ref.nu * ref.d_nu, 1e-11, ref.nu);
  expect_near_reference(mu_adj, ref.d_mu, 1e-11, ref.nu);
  expect_near_reference(ref.sigma * sigma_adj, ref.sigma * ref.d_sigma, 1e-11,
                        ref.nu);
}

}  // namespace student_t_lpdf_reference_internal

#endif
