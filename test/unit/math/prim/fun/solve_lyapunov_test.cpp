#include <stan/math/prim.hpp>
#include <test/unit/util.hpp>
#include <gtest/gtest.h>
#include <complex>
#include <limits>

// Stable A (by Gershgorin all eigenvalues have Re <= -(n + 1) < 0) keeps
// lambda_i + conj(lambda_j) away from zero.

TEST(MathFunctions, solve_lyapunov_real_known_solution) {
  using stan::math::solve_lyapunov;
  const int n = 6;
  Eigen::MatrixXd A = Eigen::MatrixXd::Random(n, n)
                      - 2.0 * n * Eigen::MatrixXd::Identity(n, n);
  Eigen::MatrixXd X_true = Eigen::MatrixXd::Random(n, n);
  Eigen::MatrixXd C = A * X_true + X_true * A.transpose();

  Eigen::MatrixXcd X = solve_lyapunov(A, C);

  EXPECT_EQ(X.rows(), n);
  EXPECT_EQ(X.cols(), n);
  // real inputs give a real solution up to roundoff
  EXPECT_LT(X.imag().norm(), 1e-12);
  EXPECT_LT((X.real() - X_true).norm(), 1e-10);
  EXPECT_LT((A * X + X * A.transpose() - C).norm(), 1e-10);
}

TEST(MathFunctions, solve_lyapunov_complex_known_solution) {
  using stan::math::solve_lyapunov;
  const int n = 6;
  Eigen::MatrixXcd A = Eigen::MatrixXcd::Random(n, n)
                       - 2.0 * n * Eigen::MatrixXcd::Identity(n, n);
  Eigen::MatrixXcd X_true = Eigen::MatrixXcd::Random(n, n);
  Eigen::MatrixXcd C = A * X_true + X_true * A.adjoint();

  Eigen::MatrixXcd X = solve_lyapunov(A, C);

  EXPECT_LT((X - X_true).norm(), 1e-10);
  EXPECT_LT((A * X + X * A.adjoint() - C).norm(), 1e-10);
}

TEST(MathFunctions, solve_lyapunov_mixed_sign_spectrum) {
  // The solution is unique whenever lambda_i + conj(lambda_j) != 0, so A
  // need not be stable. A is similar to a block triangular matrix with
  // eigenvalues 2, -3 and -1 +- 2i; no two of their real parts sum to zero.
  using stan::math::solve_lyapunov;
  Eigen::MatrixXd A(4, 4);
  A << 2, 1, 0.5, -0.3, 0, -3, 0.2, 0.7, 0, 0, -1, 2, 0, 0, -2, -1;
  Eigen::MatrixXd Q = Eigen::MatrixXd::Random(4, 4);
  A = (Q + 4.0 * Eigen::MatrixXd::Identity(4, 4)) * A
      * (Q + 4.0 * Eigen::MatrixXd::Identity(4, 4)).inverse();
  Eigen::MatrixXd X_true = Eigen::MatrixXd::Random(4, 4);
  Eigen::MatrixXd C = A * X_true + X_true * A.transpose();

  Eigen::MatrixXcd X = solve_lyapunov(A, C);

  EXPECT_LT(X.imag().norm(), 1e-10);
  EXPECT_LT((X.real() - X_true).norm(), 1e-10);
  EXPECT_LT((A * X + X * A.transpose() - C).norm(), 1e-10);
}

TEST(MathFunctions, solve_lyapunov_complex_A_real_C) {
  using stan::math::solve_lyapunov;
  const int n = 5;
  Eigen::MatrixXcd A = Eigen::MatrixXcd::Random(n, n)
                       - 2.0 * n * Eigen::MatrixXcd::Identity(n, n);
  Eigen::MatrixXd C = Eigen::MatrixXd::Random(n, n);

  Eigen::MatrixXcd X = solve_lyapunov(A, C);

  EXPECT_LT((A * X + X * A.adjoint() - C).norm(), 1e-10);
}

TEST(MathFunctions, solve_lyapunov_diagonal) {
  // for diagonal A: X(i, j) = C(i, j) / (A(i, i) + conj(A(j, j)))
  using cdouble = std::complex<double>;
  Eigen::VectorXcd a(3);
  a << cdouble(-1, 2), cdouble(-2, -0.5), cdouble(3, 1);
  Eigen::MatrixXcd A = a.asDiagonal();
  Eigen::MatrixXd C(3, 3);
  C << 1, 2, 3, 4, 5, 6, 7, 8, 9;

  Eigen::MatrixXcd X = stan::math::solve_lyapunov(A, C);

  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j) {
      const cdouble expected = C(i, j) / (a(i) + std::conj(a(j)));
      EXPECT_NEAR(X(i, j).real(), expected.real(), 1e-12);
      EXPECT_NEAR(X(i, j).imag(), expected.imag(), 1e-12);
    }
  }
}

TEST(MathFunctions, solve_lyapunov_one_by_one) {
  // a x + x conj(a) = c gives x = c / (2 Re a)
  using cdouble = std::complex<double>;
  Eigen::MatrixXd A(1, 1);
  A << -2;
  Eigen::MatrixXd C(1, 1);
  C << 3;
  Eigen::MatrixXcd X = stan::math::solve_lyapunov(A, C);
  ASSERT_EQ(X.rows(), 1);
  ASSERT_EQ(X.cols(), 1);
  EXPECT_NEAR(X(0, 0).real(), -0.75, 1e-15);
  EXPECT_NEAR(X(0, 0).imag(), 0.0, 1e-15);

  Eigen::MatrixXcd A_c(1, 1);
  A_c << cdouble(-2, 5);
  Eigen::MatrixXcd C_c(1, 1);
  C_c << cdouble(3, -1);
  Eigen::MatrixXcd X_c = stan::math::solve_lyapunov(A_c, C_c);
  EXPECT_NEAR(X_c(0, 0).real(), -0.75, 1e-15);
  EXPECT_NEAR(X_c(0, 0).imag(), 0.25, 1e-15);
}

TEST(MathFunctions, solve_lyapunov_fixed_size) {
  // fixed-size inputs must give the same dynamic-size result
  using stan::math::solve_lyapunov;
  Eigen::Matrix3d A;
  A << -1, -1, 0, 1, -1, 0.5, 0.3, -0.2, -2;
  Eigen::Matrix3d C;
  C << 1, 2, 3, 4, 5, 6, 7, 8, 9;
  Eigen::MatrixXd A_dyn = A;
  Eigen::MatrixXd C_dyn = C;

  Eigen::MatrixXcd X_fixed = solve_lyapunov(A, C);
  Eigen::MatrixXcd X_dyn = solve_lyapunov(A_dyn, C_dyn);
  EXPECT_LT((X_fixed - X_dyn).norm(), 1e-14);

  // mixed fixed and dynamic sizes
  EXPECT_LT((solve_lyapunov(A, C_dyn) - X_dyn).norm(), 1e-14);
  EXPECT_LT((solve_lyapunov(A_dyn, C) - X_dyn).norm(), 1e-14);
}

TEST(MathFunctions, solve_lyapunov_expression_inputs) {
  // Eigen expressions and temporaries must match plain inputs
  using stan::math::solve_lyapunov;
  const int n = 4;
  Eigen::MatrixXd A = Eigen::MatrixXd::Random(n, n)
                      - 2.0 * n * Eigen::MatrixXd::Identity(n, n);
  Eigen::MatrixXd C = Eigen::MatrixXd::Random(n, n);
  Eigen::MatrixXd At = A.transpose();
  Eigen::MatrixXd C2 = 2.0 * C;
  const Eigen::MatrixXd A_copy = A;
  const Eigen::MatrixXd C_copy = C;

  Eigen::MatrixXcd X_plain = solve_lyapunov(At, C2);
  EXPECT_LT((solve_lyapunov(A.transpose(), 2.0 * C) - X_plain).norm(), 1e-14);
  EXPECT_LT((solve_lyapunov(Eigen::MatrixXd(At), Eigen::MatrixXd(C2)) - X_plain)
                .norm(),
            1e-14);

  // block expressions
  Eigen::MatrixXd big = Eigen::MatrixXd::Zero(n + 2, n + 2);
  big.block(1, 1, n, n) = At;
  EXPECT_LT((solve_lyapunov(big.block(1, 1, n, n), C2) - X_plain).norm(),
            1e-14);

  // lvalue inputs are not modified
  solve_lyapunov(A, C);
  EXPECT_EQ(A, A_copy);
  EXPECT_EQ(C, C_copy);
}

TEST(MathFunctions, solve_lyapunov_matches_sylvester) {
  using stan::math::solve_lyapunov;
  using stan::math::solve_sylvester;
  const int n = 5;
  Eigen::MatrixXcd A = Eigen::MatrixXcd::Random(n, n)
                       - 2.0 * n * Eigen::MatrixXcd::Identity(n, n);
  Eigen::MatrixXcd C = Eigen::MatrixXcd::Random(n, n);
  Eigen::MatrixXcd A_adj = A.adjoint();

  Eigen::MatrixXcd X_lyap = solve_lyapunov(A, C);
  Eigen::MatrixXcd X_sylv = solve_sylvester(A, A_adj, C);

  EXPECT_LT((X_lyap - X_sylv).norm(), 1e-12);

  // real A, complex C
  Eigen::MatrixXd A_r = A.real();
  Eigen::MatrixXd A_rt = A_r.transpose();
  EXPECT_LT((solve_lyapunov(A_r, C) - solve_sylvester(A_r, A_rt, C)).norm(),
            1e-12);
}

TEST(MathFunctions, solve_lyapunov_hermitian) {
  // stable A and Hermitian negative definite C = -Q give a Hermitian
  // positive definite solution
  using stan::math::solve_lyapunov;
  const int n = 5;
  Eigen::MatrixXcd A = Eigen::MatrixXcd::Random(n, n)
                       - 2.0 * n * Eigen::MatrixXcd::Identity(n, n);
  Eigen::MatrixXcd L = Eigen::MatrixXcd::Random(n, n);
  Eigen::MatrixXcd Q = L * L.adjoint() + Eigen::MatrixXcd::Identity(n, n);

  Eigen::MatrixXcd X = solve_lyapunov(A, -Q);

  EXPECT_LT((A * X + X * A.adjoint() + Q).norm(), 1e-10);
  EXPECT_LT((X - X.adjoint()).norm(), 1e-12);
  Eigen::SelfAdjointEigenSolver<Eigen::MatrixXcd> eig(0.5 * (X + X.adjoint()));
  EXPECT_GT(eig.eigenvalues().minCoeff(), 0.0);
}

TEST(MathFunctions, solve_lyapunov_errors) {
  using stan::math::solve_lyapunov;
  Eigen::MatrixXd A = Eigen::MatrixXd::Identity(3, 3);
  Eigen::MatrixXd C = Eigen::MatrixXd::Ones(3, 3);

  // valid input does not throw
  EXPECT_NO_THROW(solve_lyapunov(A, C));

  // A not square
  Eigen::MatrixXd A_rect = Eigen::MatrixXd::Ones(3, 2);
  EXPECT_THROW(solve_lyapunov(A_rect, C), std::invalid_argument);

  // rows of C do not match A
  Eigen::MatrixXd C_rows = Eigen::MatrixXd::Ones(4, 3);
  EXPECT_THROW(solve_lyapunov(A, C_rows), std::invalid_argument);

  // cols of C do not match A
  Eigen::MatrixXd C_cols = Eigen::MatrixXd::Ones(3, 4);
  EXPECT_THROW(solve_lyapunov(A, C_cols), std::invalid_argument);

  // NaN in A stops the complex Schur iteration from converging
  Eigen::MatrixXd A_nan = A;
  A_nan(2, 0) = std::numeric_limits<double>::quiet_NaN();
  EXPECT_THROW(solve_lyapunov(A_nan, C), std::domain_error);
  Eigen::MatrixXcd A_nan_c = A_nan;
  EXPECT_THROW(solve_lyapunov(A_nan_c, C), std::domain_error);
}

TEST(MathFunctions, solve_lyapunov_zero_size) {
  Eigen::MatrixXd E(0, 0);
  Eigen::MatrixXcd X = stan::math::solve_lyapunov(E, E);
  EXPECT_EQ(X.rows(), 0);
  EXPECT_EQ(X.cols(), 0);
}
