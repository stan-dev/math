#ifdef STAN_OPENCL
#include <stan/math/opencl/rev.hpp>
#include <stan/math.hpp>
#include <gtest/gtest.h>
#include <test/unit/math/opencl/util.hpp>
#include <test/unit/math/rev/prob/neg_binomial_2_reference.hpp>
#include <test/unit/util.hpp>
#include <string>
#include <vector>

using Eigen::Array;
using Eigen::Dynamic;
using Eigen::Matrix;
using stan::math::matrix_cl;
using stan::math::var;
using stan::test::expect_near_rel;
using std::vector;

TEST(ProbDistributionsNegBinomial2LogGLM, error_checking) {
  int N = 3;
  int M = 2;

  vector<int> y{0, 1, 5};
  vector<int> y_size{0, 1, 5, 0};
  vector<int> y_value{1, 4, -23};
  Matrix<double, Dynamic, Dynamic> x(N, M);
  x << -12, 46, -42, 24, 25, 27;
  Matrix<double, Dynamic, Dynamic> x_size1(N - 1, M);
  x_size1 << -12, 46, -42, 24;
  Matrix<double, Dynamic, Dynamic> x_size2(N, M - 1);
  x_size2 << -12, 46, -42;
  Matrix<double, Dynamic, Dynamic> x_value(N, M);
  x_value << -12, 46, -42, 24, 25, -INFINITY;
  Matrix<double, Dynamic, 1> beta(M, 1);
  beta << 0.3, 2;
  Matrix<double, Dynamic, 1> beta_size(M + 1, 1);
  beta_size << 0.3, 2, 0.4;
  Matrix<double, Dynamic, 1> beta_value(M, 1);
  beta_value << 0.3, INFINITY;
  Matrix<double, Dynamic, 1> alpha(N, 1);
  alpha << 0.3, -0.8, 1.8;
  Matrix<double, Dynamic, 1> alpha_size(N - 1, 1);
  alpha_size << 0.3, -0.8;
  Matrix<double, Dynamic, 1> alpha_value(N, 1);
  alpha_value << 0.3, -0.8, NAN;
  double phi1 = 1.2;
  Matrix<double, Dynamic, 1> phi2(N, 1);
  phi2 << 0.1, 0.1, 3.2;
  Matrix<double, Dynamic, 1> phi_size(N - 1, 1);
  phi_size << 0.3, 0.8;
  Matrix<double, Dynamic, 1> phi_value1(N, 1);
  phi_value1 << 0.3, 0.8, NAN;
  Matrix<double, Dynamic, 1> phi_value2(N, 1);
  phi_value2 << 0.3, -0.8, 3;

  matrix_cl<double> x_cl(x);
  matrix_cl<double> x_size1_cl(x_size1);
  matrix_cl<double> x_size2_cl(x_size2);
  matrix_cl<double> x_value_cl(x_value);
  matrix_cl<int> y_cl(y);
  matrix_cl<int> y_size_cl(y_size);
  matrix_cl<int> y_value_cl(y_value);
  matrix_cl<double> beta_cl(beta);
  matrix_cl<double> beta_size_cl(beta_size);
  matrix_cl<double> beta_value_cl(beta_value);
  matrix_cl<double> alpha_cl(alpha);
  matrix_cl<double> alpha_size_cl(alpha_size);
  matrix_cl<double> alpha_value_cl(alpha_value);
  matrix_cl<double> phi2_cl(phi2);
  matrix_cl<double> phi_size_cl(phi_size);
  matrix_cl<double> phi_value1_cl(phi_value1);
  matrix_cl<double> phi_value2_cl(phi_value2);

  EXPECT_NO_THROW(stan::math::neg_binomial_2_log_glm_lpmf(y_cl, x_cl, alpha_cl,
                                                          beta_cl, phi1));
  EXPECT_NO_THROW(stan::math::neg_binomial_2_log_glm_lpmf(y_cl, x_cl, alpha_cl,
                                                          beta_cl, phi2_cl));

  EXPECT_THROW(stan::math::neg_binomial_2_log_glm_lpmf(y_size_cl, x_cl,
                                                       alpha_cl, beta_cl, phi1),
               std::invalid_argument);
  EXPECT_THROW(stan::math::neg_binomial_2_log_glm_lpmf(y_cl, x_size1_cl,
                                                       alpha_cl, beta_cl, phi1),
               std::invalid_argument);
  EXPECT_THROW(stan::math::neg_binomial_2_log_glm_lpmf(y_cl, x_size2_cl,
                                                       alpha_cl, beta_cl, phi1),
               std::invalid_argument);
  EXPECT_THROW(stan::math::neg_binomial_2_log_glm_lpmf(
                   y_cl, x_cl, alpha_size_cl, beta_cl, phi1),
               std::invalid_argument);
  EXPECT_THROW(stan::math::neg_binomial_2_log_glm_lpmf(y_cl, x_cl, alpha_cl,
                                                       beta_size_cl, phi1),
               std::invalid_argument);
  EXPECT_THROW(stan::math::neg_binomial_2_log_glm_lpmf(y_cl, x_cl, alpha_cl,
                                                       beta_size_cl, phi1),
               std::invalid_argument);
  EXPECT_THROW(stan::math::neg_binomial_2_log_glm_lpmf(y_cl, x_cl, alpha_cl,
                                                       beta_cl, phi_size_cl),
               std::invalid_argument);

  EXPECT_THROW(stan::math::neg_binomial_2_log_glm_lpmf(y_value_cl, x_cl,
                                                       alpha_cl, beta_cl, phi1),
               std::domain_error);
  EXPECT_THROW(stan::math::neg_binomial_2_log_glm_lpmf(y_cl, x_value_cl,
                                                       alpha_cl, beta_cl, phi1),
               std::domain_error);
  EXPECT_THROW(stan::math::neg_binomial_2_log_glm_lpmf(
                   y_cl, x_cl, alpha_value_cl, beta_cl, phi1),
               std::domain_error);
  EXPECT_THROW(stan::math::neg_binomial_2_log_glm_lpmf(y_cl, x_cl, alpha_cl,
                                                       beta_value_cl, phi1),
               std::domain_error);
  EXPECT_THROW(stan::math::neg_binomial_2_log_glm_lpmf(y_cl, x_cl, alpha_cl,
                                                       beta_cl, phi_value1_cl),
               std::domain_error);
  EXPECT_THROW(stan::math::neg_binomial_2_log_glm_lpmf(y_cl, x_cl, alpha_cl,
                                                       beta_cl, phi_value2_cl),
               std::domain_error);

  const std::string y_message = "Vector of dependent variables";
  for (int y_scalar : {-1, -2}) {
    EXPECT_THROW_MSG(stan::math::neg_binomial_2_log_glm_lpmf(
                         y_scalar, x_cl, alpha_cl, beta_cl, phi1),
                     std::domain_error, y_message);
    EXPECT_THROW_MSG(stan::math::neg_binomial_2_log_glm_lpmf(
                         y_scalar, x_cl, 0.3, beta_cl, phi1),
                     std::domain_error, y_message);
    EXPECT_THROW_MSG(stan::math::neg_binomial_2_log_glm_lpmf(
                         y_scalar, x_cl, alpha_cl, beta_cl, phi2_cl),
                     std::domain_error, y_message);
  }
}

auto neg_binomial_2_log_glm_lpmf_functor
    = [](const auto& y, const auto& x, const auto& alpha, const auto& beta,
         const auto& phi) {
        return stan::math::neg_binomial_2_log_glm_lpmf(y, x, alpha, beta, phi);
      };
auto neg_binomial_2_log_glm_lpmf_functor_propto
    = [](const auto& y, const auto& x, const auto& alpha, const auto& beta,
         const auto& phi) {
        return stan::math::neg_binomial_2_log_glm_lpmf<true>(y, x, alpha, beta,
                                                             phi);
      };

TEST(ProbDistributionsNegBinomial2LogGLM, opencl_matches_cpu_small_simple) {
  int N = 3;
  int M = 2;

  vector<int> y{0, 1, 5};
  Matrix<double, Dynamic, Dynamic> x(N, M);
  x << -12, 46, -42, 24, 25, 27;
  Matrix<double, Dynamic, 1> beta(M, 1);
  beta << 0.3, 2;
  double alpha = 0.3;
  double phi = 13.2;

  stan::math::test::compare_cpu_opencl_prim_rev(
      neg_binomial_2_log_glm_lpmf_functor, y, x, alpha, beta, phi);
  stan::math::test::compare_cpu_opencl_prim_rev(
      neg_binomial_2_log_glm_lpmf_functor_propto, y, x, alpha, beta, phi);
}

TEST(ProbDistributionsNegBinomial2LogGLM, opencl_broadcast_y) {
  int N = 3;
  int M = 2;

  int y_scal = 1;
  Matrix<double, Dynamic, Dynamic> x(N, M);
  x << -12, 46, -42, 24, 25, 27;
  Matrix<double, Dynamic, 1> beta(M, 1);
  beta << 0.3, 2;
  double alpha = 0.3;
  double phi = 13.2;

  stan::math::test::test_opencl_broadcasting_prim_rev<0>(
      neg_binomial_2_log_glm_lpmf_functor, y_scal, x, alpha, beta, phi);
  stan::math::test::test_opencl_broadcasting_prim_rev<0>(
      neg_binomial_2_log_glm_lpmf_functor_propto, y_scal, x, alpha, beta, phi);
}

TEST(ProbDistributionsNegBinomial2LogGLM, opencl_matches_cpu_zero_instances) {
  int N = 0;
  int M = 2;

  vector<int> y{};
  Matrix<double, Dynamic, Dynamic> x(N, M);
  Matrix<double, Dynamic, 1> beta(M, 1);
  beta << 0.3, 2;
  double alpha = 0.3;
  double phi = 13.2;

  stan::math::test::compare_cpu_opencl_prim_rev(
      neg_binomial_2_log_glm_lpmf_functor, y, x, alpha, beta, phi);
  stan::math::test::compare_cpu_opencl_prim_rev(
      neg_binomial_2_log_glm_lpmf_functor_propto, y, x, alpha, beta, phi);
}

TEST(ProbDistributionsNegBinomial2LogGLM, opencl_matches_cpu_zero_attributes) {
  int N = 3;
  int M = 0;

  vector<int> y{0, 1, 5};
  Matrix<double, Dynamic, Dynamic> x(N, M);
  Matrix<double, Dynamic, 1> beta(M, 1);
  double alpha = 0.3;
  double phi = 13.2;

  stan::math::test::compare_cpu_opencl_prim_rev(
      neg_binomial_2_log_glm_lpmf_functor, y, x, alpha, beta, phi);
  stan::math::test::compare_cpu_opencl_prim_rev(
      neg_binomial_2_log_glm_lpmf_functor_propto, y, x, alpha, beta, phi);
}

TEST(ProbDistributionsNegBinomial2LogGLM,
     opencl_matches_cpu_small_vector_alpha_phi) {
  int N = 3;
  int M = 2;

  vector<int> y{0, 1, 5};
  Matrix<double, Dynamic, Dynamic> x(N, M);
  x << -12, 46, -42, 24, 25, 27;
  Matrix<double, Dynamic, 1> beta(M, 1);
  beta << 0.3, 2;
  Matrix<double, Dynamic, 1> alpha(N, 1);
  alpha << 0.3, -0.8, 1.8;
  Matrix<double, Dynamic, 1> phi(N, 1);
  phi << 0.1, 0.5, 1.2;

  stan::math::test::compare_cpu_opencl_prim_rev(
      neg_binomial_2_log_glm_lpmf_functor, y, x, alpha, beta, phi);
  stan::math::test::compare_cpu_opencl_prim_rev(
      neg_binomial_2_log_glm_lpmf_functor_propto, y, x, alpha, beta, phi);
}

TEST(ProbDistributionsNegBinomial2LogGLM, opencl_matches_cpu_big) {
  int N = 153;
  int M = 71;

  vector<int> y(N);
  for (int i = 0; i < N; i++) {
    y[i] = Array<int, Dynamic, 1>::Random(1, 1).abs()(0);
  }
  Matrix<double, Dynamic, Dynamic> x
      = Matrix<double, Dynamic, Dynamic>::Random(N, M);
  Matrix<double, Dynamic, 1> beta = Matrix<double, Dynamic, 1>::Random(M, 1);
  Matrix<double, Dynamic, 1> alpha = Matrix<double, Dynamic, 1>::Random(N, 1);
  Matrix<double, Dynamic, 1> phi
      = Array<double, Dynamic, 1>::Random(N, 1).abs();

  stan::math::test::compare_cpu_opencl_prim_rev(
      neg_binomial_2_log_glm_lpmf_functor, y, x, alpha, beta, phi);
  stan::math::test::compare_cpu_opencl_prim_rev(
      neg_binomial_2_log_glm_lpmf_functor_propto, y, x, alpha, beta, phi);
}

TEST(ProbDistributionsNegBinomial2LogGLM,
     opencl_matches_cpu_small_vector_phi_scalar_alpha) {
  int N = 3;
  int M = 2;

  vector<int> y{0, 1, 5};
  Matrix<double, Dynamic, Dynamic> x(N, M);
  x << -12, 46, -42, 24, 25, 27;
  Matrix<double, Dynamic, 1> beta(M, 1);
  beta << 0.3, 2;
  double alpha = 0.3;
  Matrix<double, Dynamic, 1> phi(N, 1);
  phi << 0.1, 0.5, 1.2;
  Matrix<double, Dynamic, 1> alpha_vec(N, 1);
  alpha_vec << 0.3, -0.8, 1.8;

  stan::math::test::compare_cpu_opencl_prim_rev(
      neg_binomial_2_log_glm_lpmf_functor, y, x, alpha, beta, phi);
  stan::math::test::compare_cpu_opencl_prim_rev(
      neg_binomial_2_log_glm_lpmf_functor_propto, y, x, alpha, beta, phi);
  // and vector alpha with scalar phi
  stan::math::test::compare_cpu_opencl_prim_rev(
      neg_binomial_2_log_glm_lpmf_functor, y, x, alpha_vec, beta, 1.2);
}

TEST(ProbDistributionsNegBinomial2LogGLM, opencl_reference_values) {
  using neg_binomial_2_reference_internal::neg_binomial_2_log_glm_references;
  for (const auto& ref : neg_binomial_2_log_glm_references) {
    const int N = ref.y.size();
    matrix_cl<int> y_cl(ref.y);
    matrix_cl<double> x_cl(ref.x);
    Matrix<var, Dynamic, 1> beta(1);
    beta << ref.beta;

    // the kernel sums the partials of a scalar alpha and a scalar phi
    var alpha = ref.alpha;
    var phi = ref.phi;
    var lp = stan::math::neg_binomial_2_log_glm_lpmf(
        y_cl, x_cl, alpha, stan::math::to_matrix_cl(beta), phi);
    lp.grad();
    expect_reference(ref, lp.val(), alpha.adj(), beta(0).adj(), phi.adj());

    stan::math::set_zero_all_adjoints();
    Matrix<var, Dynamic, 1> alpha_vec
        = Matrix<double, Dynamic, 1>::Constant(N, ref.alpha).cast<var>();
    Matrix<var, Dynamic, 1> phi_vec
        = Matrix<double, Dynamic, 1>::Constant(N, ref.phi).cast<var>();
    var lp_vec = stan::math::neg_binomial_2_log_glm_lpmf(
        y_cl, x_cl, stan::math::to_matrix_cl(alpha_vec),
        stan::math::to_matrix_cl(beta), stan::math::to_matrix_cl(phi_vec));
    lp_vec.grad();
    expect_reference(ref, lp_vec.val(), alpha_vec.adj().sum(), beta(0).adj(),
                     phi_vec.adj().sum());

    // for scalar y and phi the lchoose term is computed on the host
    if (N == 1) {
      stan::math::set_zero_all_adjoints();
      var lp_host = stan::math::neg_binomial_2_log_glm_lpmf(
          ref.y[0], x_cl, alpha, stan::math::to_matrix_cl(beta), phi);
      lp_host.grad();
      expect_reference(ref, lp_host.val(), alpha.adj(), beta(0).adj(),
                       phi.adj());
    }
    stan::math::recover_memory();
  }
}

TEST(ProbDistributionsNegBinomial2LogGLM, opencl_integer_scalars_match_double) {
  using stan::math::neg_binomial_2_log_glm_lpmf;
  matrix_cl<int> y_cl(vector<int>{3, 0, 7});
  Matrix<double, Dynamic, Dynamic> x(3, 1);
  x << -1, 0, 1;
  matrix_cl<double> x_cl(x);
  Matrix<double, Dynamic, 1> beta(1);
  beta << 0.4;
  matrix_cl<double> beta_cl(beta);
  EXPECT_DOUBLE_EQ(neg_binomial_2_log_glm_lpmf(y_cl, x_cl, 1, beta_cl, 5),
                   neg_binomial_2_log_glm_lpmf(y_cl, x_cl, 1.0, beta_cl, 5.0));
}

#endif
