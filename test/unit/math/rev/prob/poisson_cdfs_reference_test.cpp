#include <stan/math/rev.hpp>
#include <test/unit/math/rev/util.hpp>
#include <test/unit/math/rev/prob/incomplete_gamma_cdfs_util.hpp>
#include <gtest/gtest.h>
#include <vector>

// References from mpmath at 60 digits by two routes, one row per branch of the
// incomplete gamma function. Values below 1e-308 are 0.

TEST_F(AgradRev, ProbDistributionsPoisson_cdf_reference) {
  stan::test::expect_cdf_reference(
      [](const auto& n, const auto& lambda) {
        return stan::math::poisson_cdf(static_cast<int>(n.val()), lambda);
      },
      std::vector<stan::test::cdf_reference<2>>{
          {{9.0, 1000.0}, 0.0, {0, 0.0}},
          {{4.0, 7.5}, 0.13206185628772061, {0, -0.072916396455036654}},
          {{199.0, 200.0}, 0.49059658199276367, {0, -0.028197727685920822}},
          {{199.0, 50.0}, 1.0, {0, -6.0876282442510865e-57}},
          {{999.0, 100.0}, 1.0, {0, 0.0}}});
}

TEST_F(AgradRev, ProbDistributionsPoisson_cdf_reference_large_count) {
  stan::test::expect_cdf_reference(
      [](const auto& n, const auto& lambda) {
        return stan::math::poisson_cdf(static_cast<int>(n.val()), lambda);
      },
      std::vector<stan::test::cdf_reference<2>>{{{999999.0, 1001000.0},
                                                 0.15865521363165971,
                                                 {0, -0.00024180950473148182}},
                                                {{2147483647.0, 2147583648.0},
                                                 0.015468101505070662,
                                                 {0, -8.390457893337276e-07}}},
      1e-9);
}

TEST_F(AgradRev, ProbDistributionsPoisson_lcdf_reference) {
  stan::test::expect_cdf_reference(
      [](const auto& n, const auto& lambda) {
        return stan::math::poisson_lcdf(static_cast<int>(n.val()), lambda);
      },
      std::vector<stan::test::cdf_reference<2>>{
          {{9.0, 1000.0}, -950.62299837015608, {0, -0.99100906329734302}},
          {{4.0, 7.5}, -2.0244848579180109, {0, -0.55213820632791284}},
          {{199.0, 200.0}, -0.71213311417597682, {0, -0.057476404689539276}},
          {{199.0, 50.0},
           -2.0247590148473564e-57,
           {0, -6.0876282442510865e-57}},
          {{999.0, 100.0}, 0.0, {0, 0.0}}});
}

TEST_F(AgradRev, ProbDistributionsPoisson_lcdf_reference_large_count) {
  stan::test::expect_cdf_reference(
      [](const auto& n, const auto& lambda) {
        return stan::math::poisson_lcdf(static_cast<int>(n.val()), lambda);
      },
      std::vector<stan::test::cdf_reference<2>>{{{999999.0, 1001000.0},
                                                 -1.8410218990178857,
                                                 {0, -0.0015241194991100415}},
                                                {{2147483647.0, 2147583648.0},
                                                 -4.168975342996486,
                                                 {0, -5.424361800694653e-05}}},
      1e-9);
}

TEST_F(AgradRev, ProbDistributionsPoisson_lccdf_reference) {
  stan::test::expect_cdf_reference(
      [](const auto& n, const auto& lambda) {
        return stan::math::poisson_lccdf(static_cast<int>(n.val()), lambda);
      },
      std::vector<stan::test::cdf_reference<2>>{
          {{9.0, 1000.0}, 0.0, {0, 0.0}},
          {{4.0, 7.5}, -0.14163482986540183, {0, 0.084011051920317913}},
          {{199.0, 200.0}, -0.67451500659035485, {0, 0.055354413985342084}},
          {{199.0, 50.0}, -130.54189961219741, {0, 3.0065939697569509}},
          {{999.0, 100.0}, -1406.8527552662533, {0, 9.0011096049482818}}});
}

TEST_F(AgradRev, ProbDistributionsPoisson_lccdf_reference_large_count) {
  stan::test::expect_cdf_reference(
      [](const auto& n, const auto& lambda) {
        return stan::math::poisson_lccdf(static_cast<int>(n.val()), lambda);
      },
      std::vector<stan::test::cdf_reference<2>>{{{999999.0, 1001000.0},
                                                 -0.17275373112418319,
                                                 {0, 0.00028740833561856501}},
                                                {{2147483647.0, 2147583648.0},
                                                 -0.015588980721978025,
                                                 {0, 8.5222814071986003e-07}}},
      1e-9);
}

TEST_F(AgradRev, ProbDistributionsPoisson_lcdf_zero_rate) {
  stan::math::var lambda = 0.0;
  stan::math::poisson_lcdf(0, lambda).grad();
  EXPECT_FLOAT_EQ(-1.0, lambda.adj());
}
