#include <stan/math/rev.hpp>
#include <test/unit/math/rev/util.hpp>
#include <test/unit/util.hpp>
#include <test/unit/math/rev/prob/incomplete_gamma_cdfs_util.hpp>
#include <gtest/gtest.h>

// References from mpmath at 60 digits by two routes. The rows are ordered from
// beta * y far above alpha to far below alpha. Values below 1e-308 are 0.

TEST_F(AgradRev, ProbDistributionsGamma_cdf_reference) {
  stan::test::expect_cdf_reference(
      [](const auto& y, const auto& alpha, const auto& beta) {
        return stan::math::gamma_cdf(y, alpha, beta);
      },
      std::vector<stan::test::cdf_reference<3>>{
          {{500.0, 10.0, 2.0}, 1.0, {0.0, 0.0, 0.0}},
          {{3.75, 5.0, 2.0},
           0.86793814371227939,
           {0.14583279291007331, -0.091699265198645124, 0.27343648670638745}},
          {{100.0, 200.0, 2.0},
           0.50940341800723633,
           {0.056395455371841644, -0.028221237507747612, 2.8197727685920822}},
          {{25.0, 200.0, 2.0},
           2.0247590148473564e-57,
           {1.2175256488502173e-56, -2.8152855212121049e-57,
            1.5219070610627716e-55}},
          {{50.0, 1000.0, 2.0}, 0.0, {0.0, 0.0, 0.0}}});
}

TEST_F(AgradRev, ProbDistributionsGamma_lcdf_reference) {
  stan::test::expect_cdf_reference(
      [](const auto& y, const auto& alpha, const auto& beta) {
        return stan::math::gamma_lcdf(y, alpha, beta);
      },
      std::vector<stan::test::cdf_reference<3>>{
          {{500.0, 10.0, 2.0}, 0.0, {0.0, 0.0, 0.0}},
          {{3.75, 5.0, 2.0},
           -0.14163482986540183,
           {0.16802210384063583, -0.10565184381278136, 0.31504144470119217}},
          {{100.0, 200.0, 2.0},
           -0.67451500659035485,
           {0.11070882797068417, -0.055400565661981318, 5.5354413985342084}},
          {{25.0, 200.0, 2.0},
           -130.54189961219741,
           {6.0131879395139018, -1.3904299230515317, 75.164849243923773}},
          {{50.0, 1000.0, 2.0},
           -1406.8527552662533,
           {18.002219209896564, -2.3031958470483342, 450.05548024741409}}});
}

TEST_F(AgradRev, ProbDistributionsGamma_lccdf_reference) {
  stan::test::expect_cdf_reference(
      [](const auto& y, const auto& alpha, const auto& beta) {
        return stan::math::gamma_lccdf(y, alpha, beta);
      },
      std::vector<stan::test::cdf_reference<3>>{
          {{500.0, 10.0, 2.0},
           -950.62299837015608,
           {-1.982018126594686, 4.6570107370619179, -495.50453164867151}},
          {{3.75, 5.0, 2.0},
           -2.0244848579180109,
           {-1.1042764126558257, 0.69436601738250379, -2.0705182737296731}},
          {{100.0, 200.0, 2.0},
           -0.71213311417597682,
           {-0.11495280937907855, 0.057524325573397242, -5.7476404689539276}},
          {{25.0, 200.0, 2.0},
           -2.0247590148473564e-57,
           {-1.2175256488502173e-56, 2.8152855212121049e-57,
            -1.5219070610627716e-55}},
          {{50.0, 1000.0, 2.0}, 0.0, {0.0, 0.0, 0.0}}});
}

TEST_F(AgradRev, ProbDistributionsGamma_cdf_reference_large_shape) {
  stan::test::expect_cdf_reference(
      [](const auto& y, const auto& alpha, const auto& beta) {
        return stan::math::gamma_cdf(y, alpha, beta);
      },
      std::vector<stan::test::cdf_reference<3>>{
          {{499500, 1000000.0, 2.0},
           0.15865521357430365,
           {0.00048426426501273852, -0.00024201106639974455,
            120.94500018693144}},
          {{500500, 1000000.0, 2.0},
           0.84134478636834031,
           {0.00048361900946296364, -0.00024193040952413304,
            121.02565711810665}},
          {{5000050000.0, 10000000000.0, 2.0},
           0.84134474607257581,
           {4.8393822278077956e-06, -2.4197032123594678e-06,
            12098.576554075185}},
          {{4998750000.0, 10000000000.0, 2.0},
           2.9015414251789483e-138,
           {1.4534473607990919e-141, -7.2663283238062179e-142,
            3.6327099973972301e-132}}},
      1e-9);
}

TEST_F(AgradRev, ProbDistributionsGamma_lcdf_reference_large_shape) {
  stan::test::expect_cdf_reference(
      [](const auto& y, const auto& alpha, const auto& beta) {
        return stan::math::gamma_lcdf(y, alpha, beta);
      },
      std::vector<stan::test::cdf_reference<3>>{
          {{499500, 1000000.0, 2.0},
           -1.8410218993793996,
           {0.0030523060295521965, -0.0015253899380142494, 762.31343088066103}},
          {{500500, 1000000.0, 2.0},
           -0.17275373112418319,
           {0.00057481667123713003, -0.00028755203983425655,
            143.84787197709178}},
          {{5000050000.0, 10000000000.0, 2.0},
           -0.1727537790186566,
           {5.7519610723168915e-06, -2.8759949160611272e-06,
            14380.046479819037}},
          {{4998750000.0, 10000000000.0, 2.0},
           -316.69150071147197,
           {0.00050092249181293445, -0.00025042993564560525,
            1251993.1529749529}}},
      1e-9);
}

TEST_F(AgradRev, ProbDistributionsGamma_lccdf_reference_large_shape) {
  stan::test::expect_cdf_reference(
      [](const auto& y, const auto& alpha, const auto& beta) {
        return stan::math::gamma_lccdf(y, alpha, beta);
      },
      std::vector<stan::test::cdf_reference<3>>{
          {{499500, 1000000.0, 2.0},
           -0.1727537310560113,
           {-0.00057558360475501262, 0.00028764790642833303,
            -143.7520052875644}},
          {{500500, 1000000.0, 2.0},
           -1.8410218990178857,
           {-0.003048238998220083, 0.0015248815591135149, -762.82180930457582}},
          {{5000050000.0, 10000000000.0, 2.0},
           -1.8410216450346824,
           {-3.0502502173811012e-05, 1.5251327343160943e-05,
            -76257.017997081872}},
          {{4998750000.0, 10000000000.0, 2.0},
           -2.9015414251789483e-138,
           {-1.4534473607990919e-141, 7.2663283238062179e-142,
            -3.6327099973972301e-132}}},
      1e-9);
}

TEST_F(AgradRev, ProbDistributionsGamma_lccdf_reference_small_shape) {
  stan::test::expect_cdf_reference(
      [](const auto& y, const auto& alpha, const auto& beta) {
        return stan::math::gamma_lccdf(y, alpha, beta);
      },
      std::vector<stan::test::cdf_reference<3>>{
          {{0.25, 9.9999999999999995e-21, 2.0},
           -46.6319247319257,
           {-4.3341141159412464, 1e+20, -0.5417642644926558}},
          {{0.5, 1e-10, 2.0},
           -24.542782888840183,
           {-3.3537500562078275, 10000000001.023207, -0.83843751405195688}},
          {{1e-200, 0.01, 1e-200},
           -0.00010057571041724391,
           {-1.0058076832357297e+194, 0.092581896823204779,
            -1.0058076832357297e+194}},
          {{1e-200, 0.5, 1e-200},
           -1.1283791670955126e-200,
           {-0.56418958354775629, 1.0393167942861111e-197,
            -0.56418958354775629}}});
}

TEST_F(AgradRev, ProbDistributionsGamma_lcdf_reference_small_y) {
  stan::test::expect_cdf_reference(
      [](const auto& y, const auto& alpha, const auto& beta) {
        return stan::math::gamma_lcdf(y, alpha, beta);
      },
      std::vector<stan::test::cdf_reference<3>>{
          {{1e-200, 0.01, 1e-200},
           -9.2046500640301131,
           {1e+198, -920.4731517397496, 1e+198}},
          {{1e-200, 0.5, 1e-200},
           -460.39623636117389,
           {5e+199, -921.07052717159685, 5e+199}}});
}

TEST_F(AgradRev, ProbDistributionsGamma_cdfs_do_not_converge) {
  stan::math::var alpha = 1e16;
  EXPECT_THROW_MSG(stan::math::gamma_lcdf(1e16, alpha, 1.0), std::domain_error,
                   "gamma_lcdf: Shape parameter gives the gamma shape 1e+16");
  EXPECT_THROW_MSG(stan::math::gamma_lccdf(1e16, 1e16, 1.0), std::domain_error,
                   "gamma_lccdf: Shape parameter gives the gamma shape 1e+16");
}
