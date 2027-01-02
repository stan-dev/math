#include <stan/math/rev.hpp>
#include <test/unit/math/rev/util.hpp>
#include <test/unit/util.hpp>
#include <test/unit/math/rev/prob/incomplete_gamma_cdfs_util.hpp>
#include <gtest/gtest.h>
#include <string>
#include <vector>

// References from mpmath at 60 digits by two routes, one row per branch of the
// incomplete gamma function. Values below 1e-308 are 0.

TEST_F(AgradRev, ProbDistributions_chi_square_cdf_reference) {
  stan::test::expect_cdf_reference(
      [](const auto& y, const auto& nu) {
        return stan::math::chi_square_cdf(y, nu);
      },
      std::vector<stan::test::cdf_reference<2>>{
          {{2000.0, 20.0}, 1.0, {0.0, 0.0}},
          {{15.0, 10.0},
           0.86793814371227939,
           {0.036458198227518327, -0.045849632599322562}},
          {{400.0, 400.0},
           0.50940341800723633,
           {0.014098863842960411, -0.014110618753873806}},
          {{100.0, 400.0},
           2.0247590148473564e-57,
           {3.0438141221255432e-57, -1.4076427606060524e-57}},
          {{200.0, 2000.0}, 0.0, {0.0, 0.0}}});
}

TEST_F(AgradRev, ProbDistributions_chi_square_lcdf_reference) {
  stan::test::expect_cdf_reference(
      [](const auto& y, const auto& nu) {
        return stan::math::chi_square_lcdf(y, nu);
      },
      std::vector<stan::test::cdf_reference<2>>{
          {{2000.0, 20.0}, 0.0, {0.0, 0.0}},
          {{15.0, 10.0},
           -0.14163482986540183,
           {0.042005525960158956, -0.05282592190639068}},
          {{400.0, 400.0},
           -0.67451500659035485,
           {0.027677206992671042, -0.027700282830990659}},
          {{100.0, 400.0},
           -130.54189961219741,
           {1.5032969848784755, -0.69521496152576584}},
          {{200.0, 2000.0},
           -1406.8527552662533,
           {4.5005548024741409, -1.1515979235241671}}});
}

TEST_F(AgradRev, ProbDistributions_chi_square_lccdf_reference) {
  stan::test::expect_cdf_reference(
      [](const auto& y, const auto& nu) {
        return stan::math::chi_square_lccdf(y, nu);
      },
      std::vector<stan::test::cdf_reference<2>>{
          {{2000.0, 20.0},
           -950.62299837015608,
           {-0.49550453164867151, 2.328505368530959}},
          {{15.0, 10.0},
           -2.0244848579180109,
           {-0.27606910316395642, 0.34718300869125189}},
          {{400.0, 400.0},
           -0.71213311417597682,
           {-0.028738202344769638, 0.028762162786698621}},
          {{100.0, 400.0},
           -2.0247590148473564e-57,
           {-3.0438141221255432e-57, 1.4076427606060524e-57}},
          {{200.0, 2000.0}, 0.0, {0.0, 0.0}}});
}

TEST_F(AgradRev, ProbDistributions_inv_gamma_cdf_reference) {
  stan::test::expect_cdf_reference(
      [](const auto& y, const auto& alpha, const auto& beta) {
        return stan::math::inv_gamma_cdf(y, alpha, beta);
      },
      std::vector<stan::test::cdf_reference<3>>{
          {{0.002, 10.0, 2.0}, 0.0, {0.0, 0.0, 0.0}},
          {{0.26666666666666666, 5.0, 2.0},
           0.1320618562877206,
           {2.0507736502979059, 0.091699265198645121, -0.27343648670638744}},
          {{0.01, 200.0, 2.0},
           0.49059658199276379,
           {563.95455371841642, 0.028221237507747613, -2.8197727685920822}},
          {{0.04, 200.0, 2.0},
           1.0,
           {7.6095353053138342e-54, 2.8152855212120961e-57,
            -1.5219070610627669e-55}},
          {{0.02, 1000.0, 2.0}, 1.0, {0.0, 0.0, 0.0}}});
}

TEST_F(AgradRev, ProbDistributions_inv_gamma_lcdf_reference) {
  stan::test::expect_cdf_reference(
      [](const auto& y, const auto& alpha, const auto& beta) {
        return stan::math::inv_gamma_lcdf(y, alpha, beta);
      },
      std::vector<stan::test::cdf_reference<3>>{
          {{0.002, 10.0, 2.0},
           -950.62299837015606,
           {495504.53164867149, 4.6570107370619179, -495.5045316486715}},
          {{0.26666666666666666, 5.0, 2.0},
           -2.024484857918011,
           {15.528887052972549, 0.6943660173825038, -2.0705182737296732}},
          {{0.01, 200.0, 2.0},
           -0.71213311417597658,
           {1149.5280937907852, 0.057524325573397229, -5.7476404689539262}},
          {{0.04, 200.0, 2.0},
           -2.0247590148473501e-57,
           {7.6095353053138342e-54, 2.8152855212120961e-57,
            -1.5219070610627669e-55}},
          {{0.02, 1000.0, 2.0}, 0.0, {0.0, 0.0, 0.0}},
          {{1e200, 0.5, 1e-200},
           -1.1283791670955126e-200,
           {0.0, 1.0393167942861111e-197, -0.56418958354775629}}});
}

TEST_F(AgradRev, ProbDistributions_inv_gamma_lccdf_reference) {
  stan::test::expect_cdf_reference(
      [](const auto& y, const auto& alpha, const auto& beta) {
        return stan::math::inv_gamma_lccdf(y, alpha, beta);
      },
      std::vector<stan::test::cdf_reference<3>>{
          {{0.002, 10.0, 2.0}, 0.0, {0.0, 0.0, 0.0}},
          {{0.26666666666666666, 5.0, 2.0},
           -0.14163482986540182,
           {-2.3628108352589412, -0.10565184381278135, 0.31504144470119216}},
          {{0.01, 200.0, 2.0},
           -0.67451500659035508,
           {-1107.0882797068419, -0.055400565661981331, 5.5354413985342096}},
          {{0.04, 200.0, 2.0},
           -130.54189961219741,
           {-3758.2424621961886, -1.3904299230515317, 75.164849243923774}},
          {{0.02, 1000.0, 2.0},
           -1406.8527552662534,
           {-45005.548024741408, -2.3031958470483343, 450.05548024741409}}});
}

TEST_F(AgradRev, ProbDistributions_inv_chi_square_cdf_reference) {
  stan::test::expect_cdf_reference(
      [](const auto& y, const auto& nu) {
        return stan::math::inv_chi_square_cdf(y, nu);
      },
      std::vector<stan::test::cdf_reference<2>>{
          {{0.0005, 20.0}, 0.0, {0.0, 0.0}},
          {{0.06666666666666667, 10.0},
           0.1320618562877206,
           {8.2030946011916234, 0.04584963259932256}},
          {{0.0025, 400.0},
           0.49059658199276379,
           {2255.8182148736657, 0.014110618753873806}},
          {{0.01, 400.0}, 1.0, {3.0438141221255337e-53, 1.407642760606048e-57}},
          {{0.005, 2000.0}, 1.0, {0.0, 0.0}}});
}

TEST_F(AgradRev, ProbDistributions_inv_chi_square_lcdf_reference) {
  stan::test::expect_cdf_reference(
      [](const auto& y, const auto& nu) {
        return stan::math::inv_chi_square_lcdf(y, nu);
      },
      std::vector<stan::test::cdf_reference<2>>{
          {{0.0005, 20.0},
           -950.62299837015606,
           {1982018.126594686, 2.328505368530959}},
          {{0.06666666666666667, 10.0},
           -2.024484857918011,
           {62.115548211890196, 0.3471830086912519}},
          {{0.0025, 400.0},
           -0.71213311417597658,
           {4598.1123751631408, 0.028762162786698614}},
          {{0.01, 400.0},
           -2.0247590148473501e-57,
           {3.0438141221255337e-53, 1.407642760606048e-57}},
          {{0.005, 2000.0}, 0.0, {0.0, 0.0}}});
}

TEST_F(AgradRev, ProbDistributions_inv_chi_square_lccdf_reference) {
  stan::test::expect_cdf_reference(
      [](const auto& y, const auto& nu) {
        return stan::math::inv_chi_square_lccdf(y, nu);
      },
      std::vector<stan::test::cdf_reference<2>>{
          {{0.0005, 20.0}, 0.0, {0.0, 0.0}},
          {{0.06666666666666667, 10.0},
           -0.14163482986540182,
           {-9.4512433410357649, -0.052825921906390677}},
          {{0.0025, 400.0},
           -0.67451500659035508,
           {-4428.3531188273676, -0.027700282830990666}},
          {{0.01, 400.0},
           -130.54189961219741,
           {-15032.969848784754, -0.69521496152576585}},
          {{0.005, 2000.0},
           -1406.8527552662534,
           {-180022.19209896563, -1.1515979235241671}}});
}

TEST_F(AgradRev, ProbDistributions_scaled_inv_chi_square_cdf_reference) {
  stan::test::expect_cdf_reference(
      [](const auto& y, const auto& nu, const auto& s) {
        return stan::math::scaled_inv_chi_square_cdf(y, nu, s);
      },
      std::vector<stan::test::cdf_reference<3>>{
          {{0.01, 20.0, 1.0}, 0.0, {0.0, 0.0, 0.0}},
          {{0.6666666666666666, 10.0, 1.0},
           0.13206185628772058,
           {0.82030946011916229, -0.0088376647419549284, -1.0937459468255497}},
          {{1.0, 400.0, 1.0},
           0.49059658199276367,
           {5.6395455371841644, 1.1754910913395298e-5, -11.279091074368329}},
          {{4.0, 400.0, 1.0},
           1.0,
           {7.6095353053138581e-56, 6.4668923007466662e-58,
            -6.0876282442510865e-55}},
          {{10.0, 2000.0, 1.0}, 1.0, {0.0, 0.0, 0.0}}});
}

TEST_F(AgradRev, ProbDistributions_scaled_inv_chi_square_lcdf_reference) {
  stan::test::expect_cdf_reference(
      [](const auto& y, const auto& nu, const auto& s) {
        return stan::math::scaled_inv_chi_square_lcdf(y, nu, s);
      },
      std::vector<stan::test::cdf_reference<3>>{
          {{0.01, 20.0, 1.0},
           -950.62299837015606,
           {99100.906329734298, -47.221947796336191, -1982.018126594686}},
          {{0.6666666666666666, 10.0, 1.0},
           -2.0244848579180111,
           {6.2115548211890203, -0.06692064605468275, -8.2820730949186933}},
          {{1.0, 400.0, 1.0},
           -0.71213311417597682,
           {11.495280937907855, 2.3960441928983279e-5, -22.99056187581571}},
          {{4.0, 400.0, 1.0},
           -2.0247590148473564e-57,
           {7.6095353053138581e-56, 6.4668923007466662e-58,
            -6.0876282442510865e-55}},
          {{10.0, 2000.0, 1.0}, 0.0, {0.0, 0.0, 0.0}},
          {{1e200, 1, 1e-100},
           -7.9788456080286536e-201,
           {0.0, 3.6733155995685158e-198, -7.9788456080286536e-101}}});
}

TEST_F(AgradRev, ProbDistributions_scaled_inv_chi_square_lccdf_reference) {
  stan::test::expect_cdf_reference(
      [](const auto& y, const auto& nu, const auto& s) {
        return stan::math::scaled_inv_chi_square_lccdf(y, nu, s);
      },
      std::vector<stan::test::cdf_reference<3>>{
          {{0.01, 20.0, 1.0}, 0.0, {0.0, 0.0, 0.0}},
          {{0.6666666666666666, 10.0, 1.0},
           -0.14163482986540179,
           {-0.9451243341035764, 0.010182367033847754, 1.2601657788047685}},
          {{1.0, 400.0, 1.0},
           -0.67451500659035485,
           {-11.070882797068417, -2.3075838319617074e-5, 22.141765594136833}},
          {{4.0, 400.0, 1.0},
           -130.54189961219741,
           {-37.582424621961887, -0.31939071530614697, 300.65939697569509}},
          {{10.0, 2000.0, 1.0},
           -1406.8527552662533,
           {-90.011096049482818, -0.70154244327675303, 1800.2219209896564}}});
}

TEST_F(
    AgradRev,
    ProbDistributions_inv_gamma_chi_square_probability_one_contributes_zero) {
  using stan::math::INFTY;
  const std::vector<double> y_zero{0.0, 0.8};
  const std::vector<double> y_inf{INFTY, 0.8};
  EXPECT_FLOAT_EQ(stan::math::chi_square_lcdf(0.8, 3.0),
                  stan::math::chi_square_lcdf(y_inf, 3.0));
  EXPECT_FLOAT_EQ(stan::math::chi_square_lccdf(0.8, 3.0),
                  stan::math::chi_square_lccdf(y_zero, 3.0));
  EXPECT_FLOAT_EQ(stan::math::inv_gamma_lccdf(0.8, 3.0, 2.0),
                  stan::math::inv_gamma_lccdf(y_zero, 3.0, 2.0));
  EXPECT_FLOAT_EQ(stan::math::inv_chi_square_lccdf(0.8, 3.0),
                  stan::math::inv_chi_square_lccdf(y_zero, 3.0));
  EXPECT_FLOAT_EQ(stan::math::scaled_inv_chi_square_lccdf(0.8, 3.0, 2.0),
                  stan::math::scaled_inv_chi_square_lccdf(y_zero, 3.0, 2.0));
}

TEST_F(AgradRev, ProbDistributions_inv_gamma_chi_square_argument_names) {
  EXPECT_THROW_MSG(stan::math::chi_square_lcdf(1.0, -1.0), std::domain_error,
                   "chi_square_lcdf: Degrees of freedom parameter is -1");
  EXPECT_THROW_MSG(stan::math::inv_gamma_lcdf(1.0, 1.0, -1.0),
                   std::domain_error, "inv_gamma_lcdf: Scale parameter is -1");
  EXPECT_THROW_MSG(stan::math::inv_chi_square_cdf(1.0, -1.0), std::domain_error,
                   "inv_chi_square_cdf: Degrees of freedom parameter is -1");
  EXPECT_THROW_MSG(stan::math::scaled_inv_chi_square_lccdf(1.0, 1.0, -1.0),
                   std::domain_error,
                   "scaled_inv_chi_square_lccdf: Scale parameter is -1");
}

TEST_F(AgradRev, ProbDistributions_inv_gamma_chi_square_edges) {
  using stan::math::INFTY;
  const double neg_inf = -INFTY;
  EXPECT_EQ(0.0, stan::math::chi_square_cdf(0.0, 3.0));
  EXPECT_EQ(1.0, stan::math::chi_square_cdf(INFTY, 3.0));
  EXPECT_EQ(0.0, stan::math::inv_chi_square_cdf(0.0, 3.0));
  EXPECT_EQ(1.0, stan::math::inv_chi_square_cdf(INFTY, 3.0));
  for (double scale : {1e-200, 1.0, 1e155}) {
    SCOPED_TRACE("scale = " + std::to_string(scale));
    EXPECT_EQ(0.0, stan::math::inv_gamma_cdf(0.0, 3.0, scale));
    EXPECT_EQ(1.0, stan::math::inv_gamma_cdf(INFTY, 3.0, scale));
    EXPECT_EQ(0.0, stan::math::scaled_inv_chi_square_cdf(0.0, 3.0, scale));
    EXPECT_EQ(neg_inf, stan::math::scaled_inv_chi_square_lcdf(0.0, 3.0, scale));
    EXPECT_EQ(0.0, stan::math::scaled_inv_chi_square_lccdf(0.0, 3.0, scale));
    EXPECT_EQ(1.0, stan::math::scaled_inv_chi_square_cdf(INFTY, 3.0, scale));
    EXPECT_EQ(0.0, stan::math::scaled_inv_chi_square_lcdf(INFTY, 3.0, scale));
    EXPECT_EQ(neg_inf,
              stan::math::scaled_inv_chi_square_lccdf(INFTY, 3.0, scale));
  }
}

TEST_F(AgradRev, ProbDistributions_inv_gamma_chi_square_int_arguments) {
  EXPECT_DOUBLE_EQ(stan::math::chi_square_lcdf(3.0, 4.0),
                   stan::math::chi_square_lcdf(3, 4));
  EXPECT_DOUBLE_EQ(stan::math::inv_gamma_lcdf(2.0, 3.0, 5.0),
                   stan::math::inv_gamma_lcdf(2, 3, 5));
  EXPECT_DOUBLE_EQ(stan::math::inv_chi_square_lccdf(3.0, 4.0),
                   stan::math::inv_chi_square_lccdf(3, 4));
  EXPECT_DOUBLE_EQ(stan::math::scaled_inv_chi_square_cdf(2.0, 3.0, 5.0),
                   stan::math::scaled_inv_chi_square_cdf(2, 3, 5));
}
