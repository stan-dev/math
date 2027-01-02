#include <stan/math/prim/functor.hpp>
#include <stan/math/prim/fun.hpp>
#include <stan/math/prim/prob.hpp>
#include <stan/math/rev.hpp>
#include <test/unit/math/rev/util.hpp>

#include <gtest/gtest.h>
#include <cmath>
#include <vector>

// CHECK THAT ALL VALID SCALAR TYPES ARE ACCEPTED
template <typename F>
inline void check_scalar_types(F& f, double value, double res, double deriv) {
  // - f: Function with a single parameter exposed, all others
  // have to be scalars
  // - value: value to be used for the parameter
  // - res: expected result of calling `f` with `value`
  // - deriv: expected result of partial of f with respect to
  // the parameter in `value`
  using stan::math::var;
  double err_tol = 2e-4;

  // type double
  EXPECT_NEAR(f(value), res, err_tol);

  // type var with derivative
  var value_var = value;
  var result_var = f(value_var);
  result_var.grad();
  EXPECT_NEAR(value_of(result_var), res, err_tol);
  EXPECT_NEAR(value_var.adj(), deriv, err_tol);
}

TEST_F(AgradRev, ProbWienerFull_wiener_full_all_scalar) {
  // tests all parameter types individually, with other
  // parameters set to double
  using stan::math::wiener_lpdf;

  std::vector<double> rt{1, 1, 1, 1, 1, 1, 1, 1, 1};
  std::vector<double> a{1, 1, 1, 1, 1, 1, 1, 1, 1};
  std::vector<double> v{1, 1, 1, 1, 1, 1, 1, 1, 1};
  std::vector<double> w{0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5};
  std::vector<double> t0{0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0};
  std::vector<double> sv{0.1, 0.1, 0.1, 0, 0.1, 0, 0, 0, 0};
  std::vector<double> sw{0.1, 0.1, 0, 0.1, 0, 0.1, 0, 0, 0};
  std::vector<double> st0{0.1, 0, 0.1, 0.1, 0, 0, 0.1, 0, 0};

  std::vector<double> result{-2.426204, -2.710348, -2.422505,
                             -2.422795, -2.70665,  -2.706812,
                             -2.419095, -2.703112, -3.790072};
  std::vector<double> drt{-5.437337, -5.436798, -5.437332, -5.434799, -5.436791,
                          -5.434801, -5.434802, -5.434802, -5.434802};
  std::vector<double> da{5.857318, 6.395031, 5.856484, 5.858549, 6.394195,
                         6.396512, 5.857722, 6.395684, 8.369604};
  std::vector<double> dv{-0.2428443, -0.2967977, -0.2436664,
                         -0.2446629, -0.297619,  -0.2991696,
                         -0.2454931, -0.3,       -0.5};
  std::vector<double> dw{-0.9891369, -0.9887305, -0.9973428,
                         -0.9915453, -0.9969335, -0.991674,
                         -0.9997794, -0.9999097, -0.9999953};
  std::vector<double> dt0{5.437337, 5.436798, 5.437332, 5.434799, 5.436791,
                          5.434801, 5.434802, 5.434802, 5.434802};
  std::vector<double> dsv{-0.06793703, -0.07047449, -0.06797882,
                          0.0,         -0.07050737, 0.0,
                          0.0,         0.0,         0.0};
  std::vector<double> dsw{-0.07406705, -0.07407386, 0.0, -0.07410901, 0.0,
                          -0.07410686, 0.0,         0.0, 0.0};
  std::vector<double> dst0{2.963915, 0.0,     2.963912, 2.962338, 0.0,
                           0.0,      2.96234, 0.0,      0.0};

  for (int i = 0; i < result.size(); i++) {
    // rt
    auto f_rt = [&](auto value) {
      return wiener_lpdf(value, a[i], t0[i], w[i], v[i], sv[i], sw[i], st0[i]);
    };
    check_scalar_types(f_rt, rt[i], result[i], drt[i]);
    // a
    auto f_a = [&](auto value) {
      return wiener_lpdf(rt[i], value, t0[i], w[i], v[i], sv[i], sw[i], st0[i]);
    };
    check_scalar_types(f_a, a[i], result[i], da[i]);
    // v
    auto f_v = [&](auto value) {
      return wiener_lpdf(rt[i], a[i], t0[i], w[i], value, sv[i], sw[i], st0[i]);
    };
    check_scalar_types(f_v, v[i], result[i], dv[i]);
    // w
    auto f_w = [&](auto value) {
      return wiener_lpdf(rt[i], a[i], t0[i], value, v[i], sv[i], sw[i], st0[i]);
    };
    check_scalar_types(f_w, w[i], result[i], dw[i]);
    // t0
    auto f_t0 = [&](auto value) {
      return wiener_lpdf(rt[i], a[i], value, w[i], v[i], sv[i], sw[i], st0[i]);
    };
    check_scalar_types(f_t0, t0[i], result[i], dt0[i]);
    // sv
    auto f_sv = [&](auto value) {
      return wiener_lpdf(rt[i], a[i], t0[i], w[i], v[i], value, sw[i], st0[i]);
    };
    check_scalar_types(f_sv, sv[i], result[i], dsv[i]);
    // sw
    auto f_sw = [&](auto value) {
      return wiener_lpdf(rt[i], a[i], t0[i], w[i], v[i], sv[i], value, st0[i]);
    };
    check_scalar_types(f_sw, sw[i], result[i], dsw[i]);
    // st0
    auto f_st0 = [&](auto value) {
      return wiener_lpdf(rt[i], a[i], t0[i], w[i], v[i], sv[i], sw[i], value);
    };
    check_scalar_types(f_st0, st0[i], result[i], dst0[i]);
  }
}

TEST_F(AgradRev, ProbWienerFullPrec_wiener_full_prec_all_scalar) {
  // tests all parameter types individually, with other parameters
  // set to double
  using stan::math::wiener_lpdf;
  double err_tol = 2e-6;

  std::vector<double> rt{1, 1, 1, 1, 1, 1, 1, 1, 1};
  std::vector<double> a{1, 1, 1, 1, 1, 1, 1, 1, 1};
  std::vector<double> v{1, 1, 1, 1, 1, 1, 1, 1, 1};
  std::vector<double> w{0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5};
  std::vector<double> t0{0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0};
  std::vector<double> sv{0.1, 0.1, 0.1, 0, 0.1, 0, 0, 0, 0};
  std::vector<double> sw{0.1, 0.1, 0, 0.1, 0, 0.1, 0, 0, 0};
  std::vector<double> st0{0.1, 0, 0.1, 0.1, 0, 0, 0.1, 0, 0};

  std::vector<double> result{-2.426204, -2.710348, -2.422505,
                             -2.422795, -2.70665,  -2.706812,
                             -2.419095, -2.703112, -3.790072};
  std::vector<double> drt{-5.437337, -5.436798, -5.437332, -5.434799, -5.436791,
                          -5.434801, -5.434802, -5.434802, -5.434802};
  std::vector<double> da{5.857318, 6.395031, 5.856484, 5.858549, 6.394195,
                         6.396512, 5.857722, 6.395684, 8.369604};
  std::vector<double> dv{-0.2428443, -0.2967977, -0.2436664,
                         -0.2446629, -0.297619,  -0.2991696,
                         -0.2454931, -0.3,       -0.5};
  std::vector<double> dw{-0.9891369, -0.9887305, -0.9973428,
                         -0.9915453, -0.9969335, -0.991674,
                         -0.9997794, -0.9999097, -0.9999953};
  std::vector<double> dt0{5.437337, 5.436798, 5.437332, 5.434799, 5.436791,
                          5.434801, 5.434802, 5.434802, 5.434802};
  std::vector<double> dsv{-0.06793703, -0.07047449, -0.06797882,
                          0.0,         -0.07050737, 0.0,
                          0.0,         0.0,         0.0};
  std::vector<double> dsw{-0.07406705, -0.07407386, 0.0, -0.07410901, 0.0,
                          -0.07410686, 0.0,         0.0, 0.0};
  std::vector<double> dst0{2.963915, 0.0,     2.963912, 2.962338, 0.0,
                           0.0,      2.96234, 0.0,      0.0};

  for (int i = 0; i < result.size(); i++) {
    // rt
    auto f_rt = [&](auto value) {
      return wiener_lpdf(value, a[i], t0[i], w[i], v[i], sv[i], sw[i], st0[i],
                         1e-6);
    };
    check_scalar_types(f_rt, rt[i], result[i], drt[i]);
    // a
    auto f_a = [&](auto value) {
      return wiener_lpdf(rt[i], value, t0[i], w[i], v[i], sv[i], sw[i], st0[i],
                         1e-6);
    };
    check_scalar_types(f_a, a[i], result[i], da[i]);
    // v
    auto f_v = [&](auto value) {
      return wiener_lpdf(rt[i], a[i], t0[i], w[i], value, sv[i], sw[i], st0[i],
                         1e-6);
    };
    check_scalar_types(f_v, v[i], result[i], dv[i]);
    // w
    auto f_w = [&](auto value) {
      return wiener_lpdf(rt[i], a[i], t0[i], value, v[i], sv[i], sw[i], st0[i],
                         1e-6);
    };
    check_scalar_types(f_w, w[i], result[i], dw[i]);
    // t0
    auto f_t0 = [&](auto value) {
      return wiener_lpdf(rt[i], a[i], value, w[i], v[i], sv[i], sw[i], st0[i],
                         1e-6);
    };
    check_scalar_types(f_t0, t0[i], result[i], dt0[i]);
    // sv
    auto f_sv = [&](auto value) {
      return wiener_lpdf(rt[i], a[i], t0[i], w[i], v[i], value, sw[i], st0[i],
                         1e-6);
    };
    check_scalar_types(f_sv, sv[i], result[i], dsv[i]);
    // sw
    auto f_sw = [&](auto value) {
      return wiener_lpdf(rt[i], a[i], t0[i], w[i], v[i], sv[i], value, st0[i],
                         1e-6);
    };
    check_scalar_types(f_sw, sw[i], result[i], dsw[i]);
    // st0
    auto f_st0 = [&](auto value) {
      return wiener_lpdf(rt[i], a[i], t0[i], w[i], v[i], sv[i], sw[i], value,
                         1e-6);
    };
    check_scalar_types(f_st0, st0[i], result[i], dst0[i]);
  }
}

// CHECK THAT ALL VALID Vector TYPES ARE ACCEPTED
template <typename F>
inline void check_vector_types(F& f, std::vector<double> value, double res) {
  // - f: Function where all inputs are vectors
  // - value: value to be used for the parameter
  // - res: expected result of calling `f` with `value`
  // - deriv: expected result of partial of f with respect to
  // the parameter in `value`
  using stan::math::var;
  double err_tol = 2e-4;

  // type double
  EXPECT_NEAR(f(value), res, err_tol);

  // type var with derivative
  var result_var = f(value);
  result_var.grad();
  EXPECT_NEAR(value_of(result_var), res, err_tol);
}

TEST_F(AgradRev, ProbWienerFull_wiener_full_all_vector) {
  // tests all parameter types individually, with other
  // parameters set to std::vector<double>
  using stan::math::wiener_lpdf;

  std::vector<double> rt{1, 1, 1, 1, 1, 1, 1, 1, 1};
  std::vector<double> a{1, 1, 1, 1, 1, 1, 1, 1, 1};
  std::vector<double> v{1, 1, 1, 1, 1, 1, 1, 1, 1};
  std::vector<double> w{0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5};
  std::vector<double> t0{0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0};
  std::vector<double> sv{0.1, 0.1, 0.1, 0, 0.1, 0, 0, 0, 0};
  std::vector<double> sw{0.1, 0.1, 0, 0.1, 0, 0.1, 0, 0, 0};
  std::vector<double> st0{0.1, 0, 0.1, 0.1, 0, 0, 0.1, 0, 0};

  double result{-24.307593};

  // rt
  auto f_rt = [&](auto value) {
    return wiener_lpdf(value, a, t0, w, v, sv, sw, st0);
  };
  check_vector_types(f_rt, rt, result);
  // a
  auto f_a = [&](auto value) {
    return wiener_lpdf(rt, value, t0, w, v, sv, sw, st0);
  };
  check_vector_types(f_a, a, result);
  // v
  auto f_v = [&](auto value) {
    return wiener_lpdf(rt, a, t0, w, value, sv, sw, st0);
  };
  check_vector_types(f_v, v, result);
  // w
  auto f_w = [&](auto value) {
    return wiener_lpdf(rt, a, t0, value, v, sv, sw, st0);
  };
  check_vector_types(f_w, w, result);
  // t0
  auto f_t0 = [&](auto value) {
    return wiener_lpdf(rt, a, value, w, v, sv, sw, st0);
  };
  check_vector_types(f_t0, t0, result);
  // sv
  auto f_sv = [&](auto value) {
    return wiener_lpdf(rt, a, t0, w, v, value, sw, st0);
  };
  check_vector_types(f_sv, sv, result);
  // sw
  auto f_sw = [&](auto value) {
    return wiener_lpdf(rt, a, t0, w, v, sv, value, st0);
  };
  check_vector_types(f_sw, sw, result);
  // st0
  auto f_st0
      = [&](auto value) { return wiener_lpdf(rt, a, t0, w, v, sv, sw, value); };
  check_vector_types(f_st0, st0, result);
}

TEST_F(AgradRev, mathRevCorrectValues_wiener_lccdf_unnorm) {
  /* Test concrete values. True values are computed in R using the R-package
   * WienR and the function WienerCDF() with its partial derivatives:
   * ccdf = cdf(big_value) - cdf
   * lccdf = log(cdf(big_value) - cdf)
   * lccdf' = ccdf'/ccdf = (cdf(big_value)'-cdf')/ccdf
   * Except the third point, where this difference loses digits: its values
   * are from the large-time series of the ccdf (50 digits, mpmath).
   */
  std::vector<double> y_vec
      = {.2, .3, 2.2, .1, 2, 1.7, 3, 2.5, 3.7, 1.8, .9, 1.5, 2};
  std::vector<double> a_vec
      = {3, 1.7, 2.4, 2, 1.2, 1.5, 4, 1.5, 1.7, 6, 1, 2.5, 2};
  std::vector<double> t0_vec
      = {0, 0, 0, 0, 0.2, 0.3, 0.1, 0.7, 1, 0.6, .1, .2, .2};
  std::vector<double> w_vec
      = {.7, .92, .9, .4, 0.5, 0.3, 0.45, 0.6, 0.8, 0.35, .4, .5, .6};
  std::vector<double> v_vec
      = {-1, -7.3, -4.9, 2.5, 1, 0.5, -0.7, 0.9, -1.4, 2, .8, -1, -.9};
  std::vector<double> sv_vec = {0, 0, 0, 0, 0.5, 0, 0, 0.7, 0.8, 0, .4, .5, .2};
  std::vector<double> sw_vec = {0, 0, 0, 0, 0, 0.1, 0, 0.2, 0, 0.3, .2, 0, .2};
  std::vector<double> st0_vec
      = {0, 0, 0, 0, 0, 0, 0.1, 0, 0.1, 0.1, .2, .3, .25};

  std::vector<double> true_lccdf
      = {-1.92033254902358,   -13.5626831740558, -33.795600277824003,
         -0.0207304574971297, -7.08470781580343, -3.44486241813253,
         -4.18311596420185,   -4.95366166391584, -7.23109216780916,
         -0.125273337362733,  -3.79815495569855, -2.96111699037856,
         -4.14929265642466};
  std::vector<double> true_grad_y
      = {-1.33001519743633,  -31.1083518155787, -12.889970183576842,
         -0.169566706752058, -3.7986585460178,  -2.31784674820993,
         -0.536530793068282, -2.48164917576694, -1.89222689054599,
         -0.484444809563098, -5.31460285637481, -0.975151391419348,
         -1.57127046017878};
  std::vector<double> true_grad_a
      = {-0.432928212420575, -0.0286062052702194, 0.35604435682103767,
         0.05132866977503,   10.5080654585197,    4.37077488076664,
         -0.193420148034756, 5.36345669388884,    5.14057131554871,
         0.11692460737807,   7.07166462218294,    0.365404340761721,
         1.53902298927608};
  std::vector<double> true_grad_t0
      = {1.33001519743633,  31.1083518155787, 12.889970183576842,
         0.169566706752058, 3.7986585460178,  2.31784674820993,
         0.536530793068282, 2.48164917576694, 1.89222689054599,
         0.484444809563098, 5.31460285637481, 0.975151391419348,
         1.57127046017878};
  std::vector<double> true_grad_w
      = {4.61303457108487,  0.611152450869066,  2.1023852348638125,
         0.139815038667115, -0.911757809733564, 1.54221437873658,
         3.63420918438666,  -1.85952752467816,  -3.65499582974638,
         -1.12442042700282, 0.262989430764412,  1.3830938669116,
         0.518345884055846};
  std::vector<double> true_grad_v
      = {1.83079071623625,   2.56351255240926,    11.40027803089135,
         0.0274975992798594, -0.960807197217193,  0.132382852324283,
         5.47350811619098,   -0.652456751242452,  1.57258003231325,
         -0.207055671666776, -0.0823432112415456, 2.18370562291933,
         2.62134233757004};
  std::vector<double> true_grad_sv = {0,
                                      0,
                                      0,
                                      0,
                                      -0.209370036446517,
                                      0,
                                      0,
                                      -0.430772737121245,
                                      1.14730002231356,
                                      0,
                                      -0.293744554675593,
                                      1.73837609123659,
                                      0.997525744657476};
  std::vector<double> true_grad_sw = {0,
                                      0,
                                      0,
                                      0,
                                      0,
                                      -0.106375521997502,
                                      0,
                                      -0.114806591325169,
                                      0,
                                      -0.201319331904563,
                                      -0.180444908443688,
                                      0,
                                      -0.17718676934793};
  std::vector<double> true_grad_st0 = {0,
                                       0,
                                       0,
                                       0,
                                       0,
                                       0,
                                       0.270517553006863,
                                       0,
                                       0.976409725660212,
                                       0.235042776747307,
                                       3.12081986216078,
                                       0.512275314141889,
                                       0.837649445725816};

  using stan::math::var;
  double err_tol_dens = 1e-4;
  double err_tol = 1e-1;
  for (int i = 0; i < y_vec.size(); i++) {
    var y = y_vec[i];
    var a = a_vec[i];
    var t0 = t0_vec[i];
    var w = w_vec[i];
    var v = v_vec[i];
    var sv = sv_vec[i];
    var sw = sw_vec[i];
    var st0 = st0_vec[i];
    var lccdf = stan::math::wiener_lccdf_unnorm(y, a, t0, w, v, sv, sw, st0);
    lccdf.grad();
    EXPECT_NEAR(lccdf.val(), true_lccdf[i], err_tol_dens);
    EXPECT_NEAR(y.adj(), true_grad_y[i], err_tol);
    EXPECT_NEAR(a.adj(), true_grad_a[i], err_tol);
    EXPECT_NEAR(t0.adj(), true_grad_t0[i], err_tol);
    EXPECT_NEAR(w.adj(), true_grad_w[i], err_tol);
    EXPECT_NEAR(v.adj(), true_grad_v[i], err_tol);
    EXPECT_NEAR(sv.adj(), true_grad_sv[i], err_tol);
    EXPECT_NEAR(sw.adj(), true_grad_sw[i], err_tol);
    EXPECT_NEAR(st0.adj(), true_grad_st0[i], err_tol);
  }
}

namespace {
struct wiener_case {
  std::vector<double> args;      // y, a, t0, w, v, sv, sw, st0
  std::vector<double> expected;  // value, then the gradient in this order
  double value_tol;
  double grad_tol;  // relative to max(1, |expected|)
};

/* References: mpmath (50 digits) for sw = st0 = 0 (lpdf) and sv = sw = st0 = 0
 * (lcdf, lccdf); otherwise quadrature of the 5-parameter density, with
 * gradients under the integral or by central differences.
 */
template <typename F>
void expect_wiener_references(const F& f,
                              const std::vector<wiener_case>& cases) {
  for (size_t i = 0; i < cases.size(); ++i) {
    std::vector<stan::math::var> x(cases[i].args.begin(), cases[i].args.end());
    stan::math::var lp = f(x);
    lp.grad();
    EXPECT_NEAR(lp.val(), cases[i].expected[0], cases[i].value_tol)
        << "case " << i;
    for (size_t k = 0; k < x.size(); ++k) {
      const double expected = cases[i].expected[k + 1];
      EXPECT_NEAR(x[k].adj(), expected,
                  cases[i].grad_tol * std::fmax(1.0, std::fabs(expected)))
          << "case " << i << ", argument " << k;
    }
    stan::math::recover_memory();
  }
}
}  // namespace

TEST_F(AgradRev, ProbWienerFull_lpdf_references) {
  expect_wiener_references(
      [](const auto& x) {
        return stan::math::wiener_lpdf(x[0], x[1], x[2], x[3], x[4], x[5], x[6],
                                       x[7]);
      },
      {// sw = st0 = 0, small density
       {{1.40338, 2.99164, 0.0, 0.217078, -4.91775, 0.0470162, 0, 0},
        {-31.029062778875129, -11.882570552710849, -4.6066508752548998,
         11.882570552710849, 19.518498453098601, 9.2151056308643184,
         3.9267522089987508, 0, 0},
        1e-6,
        1e-8},
       // underflow at a short time, sw below 1e-3
       {{3.0000000000000001e-06, 0.10000000000000001, 0, 0.0001, -10,
         0.10000000000000001, 1e-08, 0.001},
        {-1665.4275870208432, 555376585.6998632, -33332.596139793743,
         -555376585.6998632, 10368.541147452486, 0.10001997901696834,
         0.001000099800106725, 0.0092735554080942972, -999.99999999999318},
        1e-6,
        1e-6},
       // underflow at a long time
       {{10.2, 0.1, 0.2, 1e-4, -30.0, 0.1, 5e-5, 1e-3},
        {-9030.3379144485420, -865.364663872592, 98643.1370267705,
         865.364663872592, 10002.6700507408, 272.804010205697, 7441.29375966739,
         0.227254900812711, 494.322285309951},
        1e-6,
        1e-6},
       // d/dsw with st0 = 0, small density
       {{10.2, 8.0, 0.2, 1e-4, -10.0, 0.1, 5e-5, 0.0},
        {-539.34627674639635, -40.6169325975188, -9.3959721858679,
         40.6169325975188, 10070.6429283228, 98.1810756505509, 963.043270681908,
         6.03293734926645, 0.0},
        1e-6,
        1e-6},
       // d/dst0 with sw > 0, small density
       {{10.2, 8.0, 0.2, 0.5, -10.0, 0.1, 0.25, 1e-3},
        {-488.42625756357737, -41.1734783364799, -3.51612680187419,
         41.1734783364799, 72.4306217206936, 93.7323936174272, 877.668111678012,
         32.2153115886327, 20.7280690602107},
        1e-6,
        1e-6},
       // d/dsw with st0 > y - t0
       {{0.501, 0.5, 0.5, 0.5, 1.0, 0.5, 0.2, 0.3},
        {-23.72203172192728, 21439.651877785887, -85.330940582416858,
         -21439.651877785887, 104.16367572856434, 0.20369451548936232,
         0.020277897748002094, 47.08183786536835, -3.3333333333333335},
        1e-6,
        1e-6},
       // st0 below 1e-3
       {{0.44299781413932571, 1.6461951846355365, 0.28026156266868585,
         0.3565896446192226, -1.6916852545865524, 1.2893051743473565,
         0.10000000000000001, 1e-08},
        {-2.5368573000519028, 10.860487201474545, -3.4659308063264374,
         -10.860487201474545, 8.952853816511082, 1.0407293053243691,
         1.2330499340501879, 0.54018799505272874, -5.4302436641116882},
        1e-6,
        1e-6},
       // st0 much larger than the decision times: log(P / st0)
       {{100.2, 4.0, 0.2, 0.1, 27.0, 0, 0, 1000.0},
        {-6.907755279398277, 0, 2.2471545938161713e-09, 0,
         8.988618375264685e-08, 3.329117916764698e-10, 0, 0, -1e-3},
        1e-6,
        1e-6},
       // the density is more accurate than the gradients
       {{0.99574888812241924, 1.121081066754591, 0.2404428624551383,
         0.30956372231028445, 1.1943346538436019, 0.094768275450711509,
         0.4355073800180147, 0.29155904321044102},
        {-1.2223373708959206, -4.6081282043728944, 3.0341225807308079,
         4.6081282043728944, 1.1438193548604789, 0.065039375842699518,
         -0.051547133090534068, -0.54199079618308854, 2.7994164573008193},
        5e-7,
        1e-5}});
}

TEST_F(AgradRev, ProbWienerFull_lcdf_references) {
  expect_wiener_references(
      [](const auto& x) {
        return stan::math::wiener_lcdf_unnorm(x[0], x[1], x[2], x[3], x[4],
                                              x[5], x[6], x[7]);
      },
      {// small-time series
       {{0.4693881426215285, 2.2901173915641948, 0.1, 0.35423574118263701,
         4.2329665942670687, 0, 0, 0},
        {-0.45962394210453974, 4.1206910657932813, -0.67059830839645508,
         -4.1206910657932813, 2.3789919951513356, 0.35637417773431785, 0, 0, 0},
        1e-10,
        1e-8},
       // small cdf
       {{0.85, 2.6, 0.1, 0.05, -6.0, 0, 0, 0},
        {-29.880118535368172, 0.06815679734272373, -11.255645204895071,
         -0.06815679734272373, 39.515163096607246, 4.8604070561188495, 0, 0, 0},
        1e-8,
        1e-8},
       // sv and sw
       {{0.54520091427708517, 1.7495584716477295, 0.30505332833140775,
         0.29376778741039961, 2.2034724592953872, 0.56060550137195397,
         0.14611719349304031, 0.0},
        {-2.1004294695969092, 12.5103886780412, -2.41021208698703,
         -12.5103886780412, 6.05817203831149, 0.755694568011582,
         0.226041551017222, 0.323581506000001, 0.0},
        1e-7,
        1e-6}});
}

TEST_F(AgradRev, ProbWienerFull_lccdf_references) {
  expect_wiener_references(
      [](const auto& x) {
        return stan::math::wiener_lccdf_unnorm(x[0], x[1], x[2], x[3], x[4],
                                               x[5], x[6], x[7]);
      },
      {// cdf close to the probability of the upper boundary
       {{2.1, 0.55, 0.1, 0.5, -3.5, 0, 0, 0},
        {-46.609661106618847, -22.438395704279932, 115.9002611058362,
         22.438395704279932, 1.925, 7.4309826311170903, 0, 0, 0},
        1e-9,
        1e-8},
       // as above, positive drift
       {{3.0, 1.0, 0.1, 0.6, 4.5, 0, 0, 0},
        {-43.490907373843304, -15.059802200544679, 29.077213588597631,
         15.059802200544679, -5.5207653306919257, -12.948808705458113, 0, 0, 0},
        1e-9,
        1e-8},
       // cdf near half of this probability
       {{0.47, 1.5, 0.1, 0.5, 1.0, 0, 0, 0},
        {-0.9040532700230252, -2.6826235935656655, 1.3290982316866975,
         2.6826235935656655, -1.1799546268123482, 0.008505888291453672, 0, 0,
         0},
        1e-9,
        1e-8},
       // large drift, where the large-time series cancels
       {{0.3, 8.0, 0.1, 0.5, 20.0, 0, 0, 0},
        {-0.7386310716821765, -37.34293616467372, 0.9364638884831985,
         37.34293616467372, -14.983422215731176, -0.372273167900195, 0, 0, 0},
        1e-9,
        1e-8},
       // as above
       {{0.46889409548046801, 7.7714994304751883, 0.20000000000000001,
         0.32708312342108053, 25.303522278457276, 0, 0, 0},
        {-6.880932656375149, -145.09409112155848, 4.373923350591179,
         145.09409112155848, -50.51432652555105, -1.740387977242811, 0, 0, 0},
        1e-9,
        1e-8},
       // start near the boundary, where the series needs many terms
       {{1e-6, 100.0, 0.0, 0.99999, 1e3, 0, 0, 0},
        {-1.1029275898774948, -1202002.66911038, 0.013910314616485894,
         1202002.66911038, -139103.14616549198, -0.001012973876572171, 0, 0, 0},
        1e-9,
        1e-8},
       // large negative drift
       {{0.3, 4.0, 0.1, 0.2, -18.0, 0, 0, 0},
        {-116.98358583935102, -56.93754609565014, -26.107713884073398,
         56.93754609565014, 130.53856942069788, 7.066992998586314, 0, 0, 0},
        1e-9,
        1e-8},
       // st0 > y - t0
       {{0.6, 1.0, 0.5, 0.5, 1.0, 0.0, 0.0, 0.3},
        {-0.34070836357439016, -0.850496615431, 0.3784844401, 0.850496615445,
         0.992216360718, 0.264038728681, 0, 0, 0.0927560195689},
        1e-6,
        1e-6},
       // sv and st0 > y - t0
       {{0.20753147706690653, 0.96248012425856511, 0.11408699836935123,
         0.20587307426609611, 2.6537214716508419, 0.80835488843424108, 0.0,
         0.21064846346879404},
        {-0.45507152221964691, -0.578239142061406, 0.60207029331835,
         0.578239142061406, 2.63491457462573, 0.201109932917652,
         -0.0498196829121461, 0.0, 0.052228205752569},
        1e-7,
        1e-6},
       // sv, small density and ccdf
       {{2.4046853509114339, 2.2565465942623315, 0.10000000000000001,
         0.22612366245274096, -4.7800806794552146, 0.32532503611440478, 0, 0},
        {-33.043035310505338, -7.67770299765, -1.63659656694, 7.67770299603,
         11.9034387187, 10.6458336636, 36.2883480725, 0, 0},
        1e-8,
        1e-6},
       // sv, ccdf below 1e-16
       {{3.1, 2.0, 0.1, 0.5, 5.0, 0.01, 0, 0},
        {-39.052352532661321, -13.7265716431519, 5.29026166529988,
         13.7265716431519, -9.99697894788928, -14.3598466219783,
         2.0326581579936, 0, 0},
        1e-8,
        1e-6},
       // large sv and short time
       {{0.26634607145704525, 2.8397732410677659, 0.20000000000000001,
         0.12423905542660929, 1.4136459753154327, 11.471156547719527, 0, 0},
        {-0.69096337733072246787, -0.439959216052224, 0.0430024014601254,
         0.439959216052224, 0.780479839234954, 0.0680169947754051,
         -0.00282569704171647, 0.0, 0.0},
        1e-8,
        1e-6}});
}

TEST_F(AgradRev, ProbWienerFull_lcdf_lccdf_underflow) {
  // the values are -inf, because the integrals on the natural scale are 0
  std::vector<stan::math::var> x{60.0, 2.0, 0.1, 0.5, 5.0, 0.01};
  std::vector<stan::math::var> z{1e-6, 0.1, 0.0, 1e-4, -10.0, 0.1};
  stan::math::var lccdf = stan::math::wiener_lccdf_unnorm(
      x[0], x[1], x[2], x[3], x[4], x[5], 0.0, 0.0);
  stan::math::var lcdf = stan::math::wiener_lcdf_unnorm(z[0], z[1], z[2], z[3],
                                                        z[4], z[5], 0.0, 0.0);
  stan::math::var total = lccdf + lcdf;
  total.grad();
  EXPECT_LT(lccdf.val(), -700);
  EXPECT_LT(lcdf.val(), -700);
  for (size_t k = 0; k < x.size(); ++k) {
    EXPECT_TRUE(std::isfinite(x[k].adj())) << "lccdf, argument " << k;
    EXPECT_TRUE(std::isfinite(z[k].adj())) << "lcdf, argument " << k;
  }
}
