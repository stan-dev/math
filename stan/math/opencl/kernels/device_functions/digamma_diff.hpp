#ifndef STAN_MATH_OPENCL_KERNELS_DEVICE_FUNCTIONS_DIGAMMA_DIFF_HPP
#define STAN_MATH_OPENCL_KERNELS_DEVICE_FUNCTIONS_DIGAMMA_DIFF_HPP
#ifdef STAN_OPENCL

#include <stan/math/opencl/stringify.hpp>
#include <string>

namespace stan {
namespace math {
namespace opencl_kernels {

// \cond
static constexpr const char* digamma_diff_device_function
    = "\n"
      "#ifndef STAN_MATH_OPENCL_KERNELS_DEVICE_FUNCTIONS_DIGAMMA_DIFF\n"
      "#define "
      "STAN_MATH_OPENCL_KERNELS_DEVICE_FUNCTIONS_DIGAMMA_DIFF\n" STRINGIFY(
          // \endcond
          /** \ingroup opencl_device_functions
           * Return the difference of the digamma function at two arguments
           * that differ by a nonnegative offset, psi(x + d) - psi(x).
           *
           * The relative error is a few ulp if the result is in the normal
           * range. The method is that of stan::math::digamma_diff(). Needs
           * the digamma device function.
           *
           * @param x first argument, positive
           * @param d offset, nonnegative
           * @return psi(x + d) - psi(x), or NaN if x is not positive or d
           * is negative
           */
          double digamma_diff(double x, double d) {
            if (!(x > 0) || !(d >= 0)) {
              return NAN;
            }
            if (isinf(d)) {
              // NaN if x is infinite too
              return d - x;
            }
            // For a small count d, a finite sum that is exactly 1 / x at d = 1
            if (d <= 8.0 && d == floor(d)) {
              double sum = 0.0;
              for (int j = convert_int(d) - 1; j >= 0; --j) {
                sum += 1.0 / (x + j);
              }
              return sum;
            }
            // The plain difference is at least 0.7 here and does not cancel
            // much
            if (x < 10.0 && d >= 10.0) {
              return digamma(x + d) - digamma(x);
            }
            // Shift x to at least 10, where the asymptotic series is accurate
            double shift_sum = 0.0;
            double shifted_x = x;
            while (shifted_x < 10.0) {
              shift_sum += d / (shifted_x + d) / shifted_x;
              shifted_x += 1.0;
            }
            // Coefficients B_{2i} / (2i) of the series in 1 / x^2
            const double coeffs[8] = {
                1.0 / 12.0,  -1.0 / 120.0,     1.0 / 252.0, -1.0 / 240.0,
                1.0 / 132.0, -691.0 / 32760.0, 1.0 / 12.0,  -3617.0 / 8160.0};
            const double inv_x = 1.0 / shifted_x;
            const double inv_x_plus_d = 1.0 / (shifted_x + d);
            const double inv_diff = d * inv_x_plus_d * inv_x;
            const double inv_x_sq = inv_x * inv_x;
            const double inv_x_plus_d_sq = inv_x_plus_d * inv_x_plus_d;
            // Horner scheme for the divided difference of the series
            double series = coeffs[7];
            double series_diff = coeffs[7];
            for (int i = 6; i >= 0; --i) {
              series = coeffs[i] + inv_x_plus_d_sq * series;
              series_diff = series + inv_x_sq * series_diff;
            }
            return shift_sum
                   + (log1p(d / shifted_x)
                      + inv_diff
                            * (0.5 + (inv_x + inv_x_plus_d) * series_diff));
          }
          // \cond
          ) "\n#endif\n";  // NOLINT
// \endcond

}  // namespace opencl_kernels
}  // namespace math
}  // namespace stan

#endif
#endif
