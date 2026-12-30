/*!
 * \file   MechanicalEvaluatorsTest.cxx
 * \brief
 * \author Thomas Helfer
 * \date   02/05/2025
 * \copyright Copyright (C) 2018-present CEA.
 * Use, modification and distribution are subject
 * to one of the following licences:
 * - GNU Lesser General Public License (LGPL), Version 3.0. (See accompanying
 *   file LICENCE-GNU-LGPL)
 * - CECILL-C,  Version 1.0 (See accompanying files
 *   CeCILL-C_V1-en.txt and CeCILL-C_V1-fr.txt).
 */

#ifdef NDEBUG
#undef NDEBUG
#endif

#include <cmath>
#include <algorithm>
#include <memory>
#include <cstdlib>
#include <iostream>
#include "TFEL/Tests/TestCase.hxx"
#include "TFEL/Tests/TestProxy.hxx"
#include "TFEL/Tests/TestManager.hxx"
#include "MGIS/Function/BasicLinearSpace.hxx"
#include "MGIS/Function/BasicLinearQuadratureSpace.hxx"
#include "MGIS/Function/Function.hxx"
#include "MGIS/Function/FixedSizeView.hxx"
#include "MGIS/Function/FixedSizeModifier.hxx"
#include "MGIS/Function/TFEL/Mechanics.hxx"

struct MechanicalEvaluatorsTest final : public tfel::tests::TestCase {
  MechanicalEvaluatorsTest()
      : tfel::tests::TestCase("MGIS/Function", "MechanicalEvaluatorsTests") {
  }  // end of MechanicalEvaluatorsTest
  tfel::tests::TestResult execute() override {
    this->test1();
    this->test2();
    this->test3();
    this->test4();
    this->test5();
    this->test6();
    return this->result;
  }

 private:
  void test1() {
    using namespace mgis;
    using namespace mgis::function;
    constexpr auto eps = real{1e-14};
    auto space = BasicLinearSpace(1);
    auto values = std::vector<real>{1, 2, 3};
    const auto f = FunctionEvaluator<BasicLinearSpace>(space, values, 3);
    TFEL_TESTS_CHECK_EQUAL(f.getNumberOfComponents(), 3);
    TFEL_TESTS_CHECK_EQUAL(f.getDataStride(), 3);
    const auto s = view<3>(f) | as_stensor<1>;
    const auto e = vmis(s);
    TFEL_TESTS_ASSERT(std::abs(e(0) - std::sqrt(3)) < eps);
    const auto e2 = hydrostatic_stress(s);
    TFEL_TESTS_ASSERT(std::abs(e2(0) - 2) < eps);
  }
  void test2() {
    using namespace mgis;
    using namespace mgis::function;
    constexpr auto eps = real{1e-14};
    auto space = BasicLinearSpace(1);
    const auto values = std::vector<real>{1, 2, 3};
    const auto f = FunctionEvaluator<BasicLinearSpace>(space, values, 3);
    auto seq = Function<BasicLinearSpace>(space, 1);
    TFEL_TESTS_ASSERT(seq.isScalar());
    const auto ok = f | as_stensor<1> | vmis | seq;
    TFEL_TESTS_ASSERT(ok);
    TFEL_TESTS_ASSERT(std::abs(seq(0)[0] - std::sqrt(3)) < eps);
    auto seq2 = Function<BasicLinearSpace>(space, 1);
    const auto ok2 = vmis(as_stensor<1>(view<3>(f))) | seq2;
    TFEL_TESTS_ASSERT(ok2);
    TFEL_TESTS_ASSERT(std::abs(seq2(0)[0] - std::sqrt(3)) < eps);
  }
  void test3() {
    using namespace mgis;
    using namespace mgis::function;
    constexpr auto eps = real{1e-14};
    Context ctx;
    auto space = BasicLinearSpace(1);
    Function<BasicLinearSpace> pk1_function(space, 9);
    Function<BasicLinearSpace> F_function(space, 9);
    Function<BasicLinearSpace> sig_function(space, 6);
    auto pk1 = pk1_function | as_tensor<3>;
    auto F = F_function | as_tensor<3>;
    auto sig = sig_function | as_stensor<3>;
    TFEL_TESTS_STATIC_ASSERT(FunctionConcept<std::decay_t<decltype(pk1)>>);
    TFEL_TESTS_STATIC_ASSERT(EvaluatorConcept<std::decay_t<decltype(pk1)>>);
    TFEL_TESTS_STATIC_ASSERT(
        number_of_components<std::decay_t<decltype(pk1)>> == 9);
    TFEL_TESTS_ASSERT(pk1.check(ctx));
    TFEL_TESTS_CHECK_EQUAL(pk1.getNumberOfComponents(), 9);
    TFEL_TESTS_ASSERT(F.check(ctx));
    TFEL_TESTS_CHECK_EQUAL(F.getNumberOfComponents(), 9);
    // first Piola-Kirchhoff stress built from a Cauchy stress with shear
    // components and a deformation gradient with off-diagonal terms and a
    // determinant different from one
    const auto sig_ref =
        tfel::math::stensor<3u, real>{1.5, -0.8, 0.6, 0.3, -0.2, 0.1};
    const auto F_ref = tfel::math::tensor<3u, real>{
        1.1, 0.95, 1.02, 0.1, -0.05, 0.03, 0.07, -0.02, 0.04};
    pk1(0) = tfel::math::convertCauchyStressToFirstPiolaKirchhoffStress(sig_ref,
                                                                        F_ref);
    F(0) = F_ref;
    // pk1 and F are given in the global frame: Cauchy stress in the global
    // frame
    const auto cauchy = pk1 | from_pk1_to_cauchy(F);
    TFEL_TESTS_STATIC_ASSERT(EvaluatorConcept<std::decay_t<decltype(cauchy)>>);
    TFEL_TESTS_STATIC_ASSERT(
        number_of_components<std::decay_t<decltype(cauchy)>> == 6);
    TFEL_TESTS_ASSERT(cauchy.check(ctx));
    TFEL_TESTS_CHECK_EQUAL(cauchy.getNumberOfComponents(), 6);
    TFEL_TESTS_ASSERT(std::abs(cauchy(0)[0] - sig_ref[0]) < eps);
    TFEL_TESTS_ASSERT(std::abs(cauchy(0)[1] - sig_ref[1]) < eps);
    TFEL_TESTS_ASSERT(std::abs(cauchy(0)[2] - sig_ref[2]) < eps);
    TFEL_TESTS_ASSERT(std::abs(cauchy(0)[3] - sig_ref[3]) < eps);
    TFEL_TESTS_ASSERT(std::abs(cauchy(0)[4] - sig_ref[4]) < eps);
    TFEL_TESTS_ASSERT(std::abs(cauchy(0)[5] - sig_ref[5]) < eps);
    // deformation gradient computed by value
    const auto Fc = F | transform([](const auto& v) {
                      return tfel::math::tensor<3u, real>(v);
                    });
    const auto cauchy2 = pk1 | from_pk1_to_cauchy(Fc);
    TFEL_TESTS_ASSERT(cauchy2.check(ctx));
    TFEL_TESTS_ASSERT(std::abs(cauchy2(0)[0] - sig_ref[0]) < eps);
    TFEL_TESTS_ASSERT(std::abs(cauchy2(0)[3] - sig_ref[3]) < eps);
    // rotation matrix whose columns are the material axes expressed in the
    // global frame (here e_z, e_x and e_y), as the matrix of the
    // `@RotationMatrix` keyword of MTest
    const auto R = tfel::math::tmatrix<3, 3>{{0, 1, 0},  //
                                             {0, 0, 1},
                                             {1, 0, 0}};
    // evaluator of the Cauchy stress in the material frame
    const auto cauchy_r = pk1 | from_pk1_to_cauchy(F) | rotate(R);
    TFEL_TESTS_STATIC_ASSERT(
        EvaluatorConcept<std::decay_t<decltype(cauchy_r)>>);
    TFEL_TESTS_ASSERT(cauchy_r.check(ctx));
    // evaluation of the Cauchy stress in the material frame
    const auto ok = pk1 | from_pk1_to_cauchy(F) | rotate(R) | sig;
    TFEL_TESTS_ASSERT(ok);
    // rotate(R) computes R^T sig R, whose components are the ones of sig in
    // the material frame, i.e. here
    // (xx, yy, zz, xy, xz, yz) -> (zz, xx, yy, xz, yz, xy)
    TFEL_TESTS_ASSERT(std::abs(sig(0)[0] - sig_ref[2]) < eps);
    TFEL_TESTS_ASSERT(std::abs(sig(0)[1] - sig_ref[0]) < eps);
    TFEL_TESTS_ASSERT(std::abs(sig(0)[2] - sig_ref[1]) < eps);
    TFEL_TESTS_ASSERT(std::abs(sig(0)[3] - sig_ref[4]) < eps);
    TFEL_TESTS_ASSERT(std::abs(sig(0)[4] - sig_ref[5]) < eps);
    TFEL_TESTS_ASSERT(std::abs(sig(0)[5] - sig_ref[3]) < eps);
  }
  void test4() {
    using namespace mgis;
    using namespace mgis::function;
    constexpr auto eps = real{1e-14};
    Context ctx;
    auto space = BasicLinearSpace(1);
    const auto sig_ref =
        tfel::math::stensor<3u, real>{1.5, -0.8, 0.6, 0.3, -0.2, 0.1};
    const auto F_ref = tfel::math::tensor<3u, real>{
        1.1, 0.95, 1.02, 0.1, -0.05, 0.03, 0.07, -0.02, 0.04};
    // pk1 and F are given in the material frame
    const auto pk1_ref =
        tfel::math::convertCauchyStressToFirstPiolaKirchhoffStress(sig_ref,
                                                                   F_ref);
    const auto pk1_values = std::vector<real>(pk1_ref.begin(), pk1_ref.end());
    const auto F1_values = std::vector<real>(F_ref.begin(), F_ref.end());
    auto sig_values = std::vector<real>{0, 0, 0, 0, 0, 0, 0, 0, 0};
    const FunctionView<BasicLinearSpace, FunctionDataLayoutDescription{}, false>
        pk1_function(space, pk1_values, 9);
    const FunctionView<BasicLinearSpace, FunctionDataLayoutDescription{}, false>
        F_function(space, F1_values, 9);
    FunctionView<BasicLinearSpace> sig_function(space, sig_values, 6);
    // material axes e_z, e_x and e_y, as in test3
    const auto R = tfel::math::tmatrix<3, 3>{{0, 1, 0},  //
                                             {0, 0, 1},
                                             {1, 0, 0}};
    auto sig = sig_function | as_stensor<3>;
    const auto ok = pk1_function | as_tensor<3> |  //
                    from_pk1_to_cauchy(F_function | as_tensor<3>) |
                    rotate_backwards(R) | sig;
    TFEL_TESTS_ASSERT(ok);
    // rotate_backwards(R) computes R sig R^T, whose components are the ones
    // of sig in the global frame, i.e. here
    // (xx, yy, zz, xy, xz, yz) -> (yy, zz, xx, yz, xy, xz)
    TFEL_TESTS_ASSERT(std::abs(sig_values[0] - sig_ref[1]) < eps);
    TFEL_TESTS_ASSERT(std::abs(sig_values[1] - sig_ref[2]) < eps);
    TFEL_TESTS_ASSERT(std::abs(sig_values[2] - sig_ref[0]) < eps);
    TFEL_TESTS_ASSERT(std::abs(sig_values[3] - sig_ref[5]) < eps);
    TFEL_TESTS_ASSERT(std::abs(sig_values[4] - sig_ref[3]) < eps);
    TFEL_TESTS_ASSERT(std::abs(sig_values[5] - sig_ref[4]) < eps);
  }
  void test5() {
#ifndef MGIS_DISABLE_CONSTEXPR_FUNCTION_TESTS
    using namespace mgis;
    using namespace mgis::function;
    constexpr auto size = []() constexpr {
      auto space = BasicLinearSpace{2};
      auto f = Function<BasicLinearSpace>{space, 3};
      auto v = f | as_tvector<3>;
      return v.getNumberOfComponents();
    }
    ();
    TFEL_TESTS_STATIC_ASSERT(size == 3);
#endif /* MGIS_DISABLE_CONSTEXPR_FUNCTION_TESTS */
  }
  void test6() {
    using namespace mgis;
    using namespace mgis::function;
    constexpr auto eps = real{1e-14};
    auto ctx = Context{};
    auto space = BasicLinearSpace{2};
    auto dS_dEGL = Function<BasicLinearSpace>{space, 36};
    auto K = Function<BasicLinearSpace>{space, 36};
    auto F0 = Function<BasicLinearSpace>{space, 9};
    auto F1 = Function<BasicLinearSpace>{space, 9};
    auto s = Function<BasicLinearSpace>{space, 6};
    for (size_type i = 0; i != 2; ++i) {
      for (size_type k = 0; k != 36; ++k) {
        dS_dEGL(i)[k] = static_cast<real>(1 + k + 36 * i);
      }
    }
    const auto op =
        convert_finite_strain_stiffness<FiniteStrainStiffnessKind::DS_DC,
                                        FiniteStrainStiffnessKind::DS_DEGL>(
            F0 | as_tensor<3>, F1 | as_tensor<3>, s | as_stensor<3>);

    auto Kv = K | as_st2tost2<3>;
    const auto ok = assign(ctx, Kv, dS_dEGL | as_st2tost2<3> | op);
    // dS_dC is dS_dEGL / 2 since EGL = (C - I) / 2
    for (size_type i = 0; i != 2; ++i) {
      for (size_type k = 0; k != 36; ++k) {
        TFEL_TESTS_ASSERT(std::abs(K(i)[k] - dS_dEGL(i)[k] / 2) < eps);
      }
    }
    TFEL_TESTS_ASSERT(ok);
    // conversion to a tangent operator of another type, which depends on
    // the deformation gradients and on the stress: two different
    // deformation gradients and a stress with shear components
    const auto F0_ref = tfel::math::tensor<3u, real>{
        1.0, 1.01, 0.99, 0.02, 0.01, -0.01, 0.03, 0.0, 0.01};
    const auto F1_ref = tfel::math::tensor<3u, real>{
        1.1, 0.95, 1.02, 0.1, -0.05, 0.03, 0.07, -0.02, 0.04};
    const auto s_ref =
        tfel::math::stensor<3u, real>{1.5, -0.8, 0.6, 0.3, -0.2, 0.1};
    for (size_type i = 0; i != 2; ++i) {
      std::copy(F0_ref.begin(), F0_ref.end(), F0(i).begin());
      std::copy(F1_ref.begin(), F1_ref.end(), F1(i).begin());
      std::copy(s_ref.begin(), s_ref.end(), s(i).begin());
    }
    auto dsig_dF = Function<BasicLinearSpace>{space, 54};
    const auto op2 =
        convert_finite_strain_stiffness<FiniteStrainStiffnessKind::DSIG_DF,
                                        FiniteStrainStiffnessKind::DS_DEGL>(
            F0 | as_tensor<3>, F1 | as_tensor<3>, s | as_stensor<3>);
    TFEL_TESTS_ASSERT(
        assign(ctx, dsig_dF | as_t2tost2<3>, dS_dEGL | as_st2tost2<3> | op2));
    using TangentOperator =
        tfel::material::FiniteStrainBehaviourTangentOperatorBase;
    for (size_type i = 0; i != 2; ++i) {
      auto K_ref = tfel::math::st2tost2<3u, real>{};
      for (size_type k = 0; k != 36; ++k) {
        K_ref.begin()[k] = dS_dEGL(i)[k];
      }
      const auto dsig_dF_ref =
          tfel::material::convert<TangentOperator::DSIG_DF,
                                  TangentOperator::DS_DEGL, 3u, real>(
              K_ref, F0_ref, F1_ref, s_ref);
      for (size_type k = 0; k != 54; ++k) {
        const auto v = dsig_dF_ref.begin()[k];
        TFEL_TESTS_ASSERT(std::abs(dsig_dF(i)[k] - v) <
                          eps * std::max(real{1}, std::abs(v)));
      }
    }
  }  // end of test6
};

TFEL_TESTS_GENERATE_PROXY(MechanicalEvaluatorsTest, "MechanicalEvaluatorsTest");

/* coverity [UNCAUGHT_EXCEPT]*/
int main() {
  auto& m = tfel::tests::TestManager::getTestManager();
  m.addTestOutput(std::cout);
  m.addXMLTestOutput("MechanicalEvaluatorsTest.xml");
  return m.execute().success() ? EXIT_SUCCESS : EXIT_FAILURE;
}
