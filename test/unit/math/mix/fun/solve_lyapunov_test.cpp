#include <test/unit/math/test_ad.hpp>
#include <limits>

namespace solve_lyapunov_test {

// Real scalar depending on both Re X and Im X, so both carry adjoints
template <typename MatX>
stan::math::var weighted_sum(const MatX& X, const Eigen::MatrixXd& W_re,
                             const Eigen::MatrixXd& W_im) {
  stan::math::var result = 0;
  for (Eigen::Index c = 0; c < X.cols(); ++c) {
    for (Eigen::Index r = 0; r < X.rows(); ++r) {
      result += W_re(r, c) * X(r, c).real() + W_im(r, c) * X(r, c).imag();
    }
  }
  return result;
}

}  // namespace solve_lyapunov_test

TEST(mathMixMatFun, solve_lyapunov) {
  auto f = [](const auto& a, const auto& c) {
    return stan::math::solve_lyapunov(a, c);
  };

  // A has a complex eigenvalue pair, so the complex Schur path is used
  Eigen::MatrixXd A(3, 3);
  A << -1, -1, 0, 1, -1, 0.5, 0.3, -0.2, -2;
  Eigen::MatrixXd C(3, 3);
  C << 1, 2, 3, 4, 5, 6, 7, 8, 9;
  stan::test::expect_ad(f, A, C);
  // expect_ad_matvar does not apply: the result has complex<var> scalars,
  // which have no var_value<Matrix> form. See solve_lyapunov_varmat.
}

TEST(mathMixMatFun, solve_lyapunov_errors) {
  // expect_ad checks that every autodiff type throws when double does
  auto f = [](const auto& a, const auto& c) {
    return stan::math::solve_lyapunov(a, c);
  };
  Eigen::MatrixXd A(3, 3);
  A << -1, -1, 0, 1, -1, 0.5, 0.3, -0.2, -2;
  Eigen::MatrixXd C(3, 3);
  C << 1, 2, 3, 4, 5, 6, 7, 8, 9;

  Eigen::MatrixXd A_rect = Eigen::MatrixXd::Ones(3, 2);
  stan::test::expect_ad(f, A_rect, C);
  Eigen::MatrixXd C_rows = Eigen::MatrixXd::Ones(2, 3);
  stan::test::expect_ad(f, A, C_rows);
  Eigen::MatrixXd C_cols = Eigen::MatrixXd::Ones(3, 2);
  stan::test::expect_ad(f, A, C_cols);

  // NaN in A stops the complex Schur iteration from converging
  Eigen::MatrixXd A_nan = A;
  A_nan(2, 0) = std::numeric_limits<double>::quiet_NaN();
  stan::test::expect_ad(f, A_nan, C);
}

TEST(mathMixMatFun, solve_lyapunov_mixed_sign_spectrum) {
  // A is not stable (eigenvalues about 2.10, -3.04 and -1.03 +- 2.00i), but
  // no two eigenvalues have real parts summing to zero, so X is unique
  auto f = [](const auto& a, const auto& c) {
    return stan::math::solve_lyapunov(a, c);
  };
  Eigen::MatrixXd A(4, 4);
  A << 2, 1, 0.5, -0.3, 0.4, -3, 0.2, 0.7, 0.1, -0.2, -1, 2, 0.3, 0.1, -2, -1;
  Eigen::MatrixXd C(4, 4);
  C << 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16;
  stan::test::expect_ad(f, A, C);
}

TEST(mathMixMatFun, solve_lyapunov_one_by_one) {
  auto f = [](const auto& a, const auto& c) {
    return stan::math::solve_lyapunov(a, c);
  };
  using cdouble = std::complex<double>;
  Eigen::MatrixXd A(1, 1);
  A << -2;
  Eigen::MatrixXd C(1, 1);
  C << 3;
  stan::test::expect_ad(f, A, C);

  Eigen::MatrixXcd A_c(1, 1);
  A_c << cdouble(-2, 5);
  Eigen::MatrixXcd C_c(1, 1);
  C_c << cdouble(3, -1);
  stan::test::expect_ad(f, A_c, C_c);
}

TEST(mathMixMatFun, solve_lyapunov_expression_inputs) {
  // Eigen expressions for A and C must reach every autodiff overload
  auto f = [](const auto& a, const auto& c) {
    return stan::math::solve_lyapunov(a.transpose(), 2.0 * c);
  };
  Eigen::MatrixXd A(3, 3);
  A << -1, -1, 0, 1, -1, 0.5, 0.3, -0.2, -2;
  Eigen::MatrixXd C(3, 3);
  C << 1, 2, 3, 4, 5, 6, 7, 8, 9;
  stan::test::expect_ad(f, A, C);

  using cdouble = std::complex<double>;
  Eigen::MatrixXcd A_c(2, 2);
  A_c << cdouble(-4, 1), cdouble(1, -0.5), cdouble(-1, 0.3), cdouble(-3, -0.2);
  Eigen::MatrixXcd C_c(2, 2);
  C_c << cdouble(1, 2), cdouble(-0.5, 1), cdouble(3, -1), cdouble(0.7, 0.2);
  stan::test::expect_ad(f, A_c, C_c);
}

TEST(mathMixMatFun, solve_lyapunov_fixed_size) {
  // fixed-size inputs must match dynamic-size inputs
  auto f = [](const auto& a, const auto& c) {
    return stan::math::solve_lyapunov(a, c);
  };
  Eigen::Matrix3d A;
  A << -1, -1, 0, 1, -1, 0.5, 0.3, -0.2, -2;
  Eigen::Matrix3d C;
  C << 1, 2, 3, 4, 5, 6, 7, 8, 9;
  stan::test::expect_ad(f, A, C);
}

TEST(mathMixMatFun, solve_lyapunov_complex) {
  auto f = [](const auto& a, const auto& c) {
    return stan::math::solve_lyapunov(a, c);
  };
  using cdouble = std::complex<double>;

  // eigenvalue sums lambda_i + conj(lambda_j) have real part around -7
  Eigen::MatrixXcd A(2, 2);
  A << cdouble(-4, 1), cdouble(1, -0.5), cdouble(-1, 0.3), cdouble(-3, -0.2);
  Eigen::MatrixXcd C(2, 2);
  C << cdouble(1, 2), cdouble(-0.5, 1), cdouble(3, -1), cdouble(0.7, 0.2);
  stan::test::expect_ad(f, A, C);

  // real system, complex right-hand side
  Eigen::MatrixXd A_r = A.real();
  stan::test::expect_ad(f, A_r, C);

  // complex system, real right-hand side
  Eigen::MatrixXd C_r = C.real();
  stan::test::expect_ad(f, A, C_r);
}

TEST(mathMixMatFun, solve_lyapunov_triangular) {
  // Schur of a triangular matrix deflates on exact zeros, which must not
  // drop the tangents of the zero entries
  auto f = [](const auto& a, const auto& c) {
    return stan::math::solve_lyapunov(a, c);
  };
  Eigen::MatrixXd A(3, 3);
  A << -5, 2, -1, 0, -6, 1, 0, 0, -4;
  Eigen::MatrixXd C(3, 3);
  C << 1, 2, 3, 4, 5, 6, 7, 8, 9;
  stan::test::expect_ad(f, A, C);
}

TEST(mathMixMatFun, solve_lyapunov_varmat) {
  // var_value<Matrix> inputs must give the same value and adjoints as
  // Matrix<var> inputs
  using solve_lyapunov_test::weighted_sum;
  using stan::math::var;
  using stan::math::var_value;
  Eigen::MatrixXd A(3, 3);
  A << -1, -1, 0, 1, -1, 0.5, 0.3, -0.2, -2;
  Eigen::MatrixXd C(3, 3);
  C << 1, 2, 3, 4, 5, 6, 7, 8, 9;
  Eigen::MatrixXd W_re(3, 3);
  W_re << 0.3, -1.2, 0.7, 2.1, -0.4, 1.5, -0.6, 0.9, 1.1;
  Eigen::MatrixXd W_im(3, 3);
  W_im << -0.8, 0.6, 1.9, -1.1, 0.2, -0.5, 0.4, -1.3, 0.8;

  var_value<Eigen::MatrixXd> A_vm(A);
  var_value<Eigen::MatrixXd> C_vm(C);
  var f_vm = weighted_sum(stan::math::solve_lyapunov(A_vm, C_vm), W_re, W_im);
  f_vm.grad();
  const double val_vm = f_vm.val();
  Eigen::MatrixXd adj_A_vm = A_vm.adj();
  Eigen::MatrixXd adj_C_vm = C_vm.adj();
  stan::math::recover_memory();

  auto A_mv = stan::math::to_var(A);
  auto C_mv = stan::math::to_var(C);
  var f_mv = weighted_sum(stan::math::solve_lyapunov(A_mv, C_mv), W_re, W_im);
  f_mv.grad();

  stan::test::expect_near_rel("value", val_vm, f_mv.val());
  stan::test::expect_near_rel("adjoint of A", adj_A_vm,
                              Eigen::MatrixXd(A_mv.adj()));
  stan::test::expect_near_rel("adjoint of C", adj_C_vm,
                              Eigen::MatrixXd(C_mv.adj()));
  stan::math::recover_memory();
}

TEST(mathMixMatFun, solve_lyapunov_result_is_independent) {
  // Writing into the result must not change what the reverse pass reads:
  // after X(0, 0) = 2 X(0, 0), d Re X(0, 0) / dC must double
  using stan::math::var;
  Eigen::MatrixXd A(2, 2);
  A << -4, 1, -1, -3;
  Eigen::MatrixXd C(2, 2);
  C << 1, 2, 3, 4;

  auto C1 = stan::math::to_var(C);
  auto X1 = stan::math::solve_lyapunov(A, C1);
  var f1 = X1(0, 0).real();
  f1.grad();
  Eigen::MatrixXd adj_C = C1.adj();
  stan::math::recover_memory();

  auto C2 = stan::math::to_var(C);
  auto X2 = stan::math::solve_lyapunov(A, C2);
  X2(0, 0) = 2.0 * X2(0, 0);
  var f2 = X2(0, 0).real();
  f2.grad();
  stan::test::expect_near_rel("adjoint of C", Eigen::MatrixXd(2.0 * adj_C),
                              Eigen::MatrixXd(C2.adj()));
  stan::math::recover_memory();
}
