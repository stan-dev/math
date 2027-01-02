#include <stan/math/rev.hpp>
#include <test/unit/math/rev/util.hpp>
#include <test/unit/math/rev/prob/student_t_lpdf_reference.hpp>
#include <gtest/gtest.h>

TEST_F(AgradRev, ProbDistributionsStudentT_reference_values) {
  using stan::math::var;
  for (const auto& ref : student_t_lpdf_reference_internal::references) {
    var y = ref.y;
    var nu = ref.nu;
    var mu = ref.mu;
    var sigma = ref.sigma;
    var lp = stan::math::student_t_lpdf(y, nu, mu, sigma);
    lp.grad();
    expect_reference(ref, lp.val(), y.adj(), nu.adj(), mu.adj(), sigma.adj());
    stan::math::recover_memory();
  }
}
