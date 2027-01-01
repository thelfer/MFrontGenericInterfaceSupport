/*!
 * \file   Integrate.cxx
 * \brief
 * \author Thomas Helfer
 * \date   06/11/2018
 * \copyright Copyright (C) 2018-present CEA.
 * Use, modification and distribution are subject
 * to one of the following licences:
 * - GNU Lesser General Public License (LGPL), Version 3.0. (See accompanying
 *   file LICENCE-GNU-LGPL)
 * - CECILL-C,  Version 1.0 (See accompanying files
 *   CeCILL-C_V1-en.txt and CeCILL-C_V1-fr.txt).
 */

#include <string>
#include <algorithm>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include "MGIS/Raise.hxx"
#include "MGIS/ThreadPool.hxx"
#include "MGIS/Behaviour/BehaviourData.hxx"
#include "MGIS/Behaviour/MaterialDataManager.hxx"
#include "MGIS/Behaviour/Integrate.hxx"
#include "MGIS/Python/NumPySupport.hxx"
#include "MGIS/Python/BehaviourDataView.hxx"

void declareIntegrate(pybind11::module_&);

/*!
 * \brief check that the arrays of a behaviour data have the sizes needed by the
 * given behaviour. The behaviours are not compared, since loading the same
 * behaviour twice is legitimate.
 * \param[in] d: behaviour data
 * \param[in] b: behaviour
 */
static void checkBehaviourDataLayout(const mgis::behaviour::BehaviourData& d,
                                     const mgis::behaviour::Behaviour& b) {
  const auto check = [](const char* const n, const mgis::size_type s,
                        const mgis::size_type e) {
    if (s != e) {
      mgis::raise(
          "the behaviour data does not match the behaviour: the array of the " +
          std::string{n} + " holds " + std::to_string(s) + " values (" +
          std::to_string(e) + " expected)");
    }
  };
  const auto h = b.hypothesis;
  for (const auto* const s : {&d.s0, &d.s1}) {
    check("gradients", s->gradients.size(), getArraySize(b.gradients, h));
    check("thermodynamic forces", s->thermodynamic_forces.size(),
          getArraySize(b.thermodynamic_forces, h));
    check("material properties", s->material_properties.size(),
          getArraySize(b.mps, h));
    check("internal state variables", s->internal_state_variables.size(),
          getArraySize(b.isvs, h));
    check("external state variables", s->external_state_variables.size(),
          getArraySize(b.esvs, h));
  }
  check("tangent operator blocks", d.K.size(),
        std::max(getTangentOperatorArraySize(b), mgis::size_type{1}));
}  // end of checkBehaviourDataLayout

static int integrateBehaviourData1(mgis::behaviour::BehaviourData& d,
                                   const mgis::behaviour::Behaviour& b) {
  checkBehaviourDataLayout(d, b);
  auto v = mgis::behaviour::make_view(d);
  const auto s = mgis::behaviour::integrate(v, b);
  return s;
}  // end of integrateBehaviourData

static int integrateBehaviourData2(
    mgis::behaviour::BehaviourData& d,
    const mgis::behaviour::Behaviour& b,
    const mgis::behaviour::BehaviourIntegrationOptions& o) {
  checkBehaviourDataLayout(d, b);
  auto v = mgis::behaviour::make_view(d);
  return mgis::behaviour::integrate(v, b, o);
}  // end of integrateBehaviourData2

static int integrateDebugBehaviourData1(mgis::behaviour::BehaviourData& d,
                                        const mgis::behaviour::Behaviour& b) {
  checkBehaviourDataLayout(d, b);
  auto v = mgis::behaviour::make_view(d);
  const auto s = mgis::behaviour::integrate_debug(v, b);
  return s;
}  // end of integrateDebugBehaviourData

/*!
 * \brief check the layout of the behaviour data held by a view
 * \param[in] v: view
 * \param[in] b: behaviour
 */
static void checkBehaviourDataLayout(const mgis::python::BehaviourDataView& v,
                                     const mgis::behaviour::Behaviour& b) {
  checkBehaviourDataLayout(v.data.cast<const mgis::behaviour::BehaviourData&>(),
                           b);
}  // end of checkBehaviourDataLayout

static int integrateBehaviourDataView(mgis::python::BehaviourDataView& v,
                                      const mgis::behaviour::Behaviour& b) {
  checkBehaviourDataLayout(v, b);
  return mgis::behaviour::integrate(v, b);
}  // end of integrateBehaviourDataView

static int integrateBehaviourDataView2(
    mgis::python::BehaviourDataView& v,
    const mgis::behaviour::Behaviour& b,
    const mgis::behaviour::BehaviourIntegrationOptions& o) {
  checkBehaviourDataLayout(v, b);
  return mgis::behaviour::integrate(v, b, o);
}  // end of integrateBehaviourDataView2

static int integrateDebugBehaviourDataView(
    mgis::python::BehaviourDataView& v, const mgis::behaviour::Behaviour& b) {
  checkBehaviourDataLayout(v, b);
  return mgis::behaviour::integrate_debug(v, b);
}  // end of integrateDebugBehaviourDataView

static int BehaviourDataView_executeInitializeFunction(
    mgis::python::BehaviourDataView& v,
    const mgis::behaviour::Behaviour& b,
    const std::string& n) {
  checkBehaviourDataLayout(v, b);
  return mgis::behaviour::executeInitializeFunction(v, b, n);
}

static int BehaviourDataView_executeInitializeFunction2(
    mgis::python::BehaviourDataView& v,
    const mgis::behaviour::Behaviour& b,
    const std::string& n,
    pybind11::object i) {
  checkBehaviourDataLayout(v, b);
  // the converted array must outlive the span
  const auto a = pybind11::array_t<double>(i);
  const auto inputs = mgis::python::mgis_convert_to_span(a);
  return mgis::behaviour::executeInitializeFunction(v, b, n, inputs);
}

static mgis::behaviour::BehaviourIntegrationResult
MaterialDataManager_executeInitializeFunction(
    mgis::behaviour::MaterialDataManager& m, const std::string& n) {
  return mgis::behaviour::executeInitializeFunction(m, n);
}

static mgis::behaviour::BehaviourIntegrationResult
MaterialDataManager_executeInitializeFunction1(
    mgis::behaviour::MaterialDataManager& m,
    const std::string& n,
    const mgis::size_type b,
    const mgis::size_type e) {
  return mgis::behaviour::executeInitializeFunction(m, n, b, e);
}

static mgis::behaviour::MultiThreadedBehaviourIntegrationResult
MaterialDataManager_executeInitializeFunction2(
    mgis::ThreadPool& t,
    mgis::behaviour::MaterialDataManager& m,
    const std::string& n) {
  return mgis::behaviour::executeInitializeFunction(t, m, n);
}

static mgis::behaviour::BehaviourIntegrationResult
MaterialDataManager_executeInitializeFunction3(
    mgis::behaviour::MaterialDataManager& m,
    const std::string& n,
    pybind11::object i) {
  // the converted array must outlive the span
  const auto a = pybind11::array_t<double>(i);
  const auto inputs = mgis::python::mgis_convert_to_span(a);
  return mgis::behaviour::executeInitializeFunction(m, n, inputs);
}

static mgis::behaviour::BehaviourIntegrationResult
MaterialDataManager_executeInitializeFunction4(
    mgis::behaviour::MaterialDataManager& m,
    const std::string& n,
    pybind11::object i,
    const mgis::size_type b,
    const mgis::size_type e) {
  // the converted array must outlive the span
  const auto a = pybind11::array_t<double>(i);
  const auto inputs = mgis::python::mgis_convert_to_span(a);
  return mgis::behaviour::executeInitializeFunction(m, n, inputs, b, e);
}

static mgis::behaviour::MultiThreadedBehaviourIntegrationResult
MaterialDataManager_executeInitializeFunction5(
    mgis::ThreadPool& t,
    mgis::behaviour::MaterialDataManager& m,
    const std::string& n,
    pybind11::object i) {
  // the converted array must outlive the span
  const auto a = pybind11::array_t<double>(i);
  const auto inputs = mgis::python::mgis_convert_to_span(a);
  return mgis::behaviour::executeInitializeFunction(t, m, n, inputs);
}

static int BehaviourDataView_executePostProcessing(
    pybind11::object o,
    mgis::python::BehaviourDataView& v,
    const mgis::behaviour::Behaviour& b,
    const std::string& n) {
  checkBehaviourDataLayout(v, b);
  // the converted array must outlive the span
  const auto a = mgis::python::mgis_convert_to_mutable_array(o);
  const auto output = mgis::python::mgis_convert_to_span(a);
  return mgis::behaviour::executePostProcessing(output, v, b, n);
}

static mgis::behaviour::BehaviourIntegrationResult
MaterialDataManager_executePostProcessing(
    pybind11::object o,
    mgis::behaviour::MaterialDataManager& m,
    const std::string& n) {
  // the converted array must outlive the span
  const auto a = mgis::python::mgis_convert_to_mutable_array(o);
  const auto output = mgis::python::mgis_convert_to_span(a);
  return mgis::behaviour::executePostProcessing(output, m, n);
}

static mgis::behaviour::BehaviourIntegrationResult
MaterialDataManager_executePostProcessing2(
    pybind11::object o,
    mgis::behaviour::MaterialDataManager& m,
    const std::string& n,
    const mgis::size_type b,
    const mgis::size_type e) {
  // the converted array must outlive the span
  const auto a = mgis::python::mgis_convert_to_mutable_array(o);
  const auto output = mgis::python::mgis_convert_to_span(a);
  return mgis::behaviour::executePostProcessing(output, m, n, b, e);
}

static mgis::behaviour::MultiThreadedBehaviourIntegrationResult
MaterialDataManager_executePostProcessing3(
    pybind11::object o,
    mgis::ThreadPool& t,
    mgis::behaviour::MaterialDataManager& m,
    const std::string& n) {
  // the converted array must outlive the span
  const auto a = mgis::python::mgis_convert_to_mutable_array(o);
  const auto output = mgis::python::mgis_convert_to_span(a);
  return mgis::behaviour::executePostProcessing(output, t, m, n);
}

static pybind11::str BehaviourIntegrationResult_getErrorMessage(
    const mgis::behaviour::BehaviourIntegrationResult& r) {
  // a truncated message may end in the middle of a multibyte character
  return pybind11::bytes(r.error_message).attr("decode")("utf-8", "replace");
}  // end of BehaviourIntegrationResult_getErrorMessage

void declareIntegrate(pybind11::module_& m) {
  using namespace pybind11::literals;
  using namespace mgis::behaviour;

  pybind11::enum_<IntegrationType>(m, "IntegrationType")
      .value("PREDICTION_TANGENT_OPERATOR",
             IntegrationType::PREDICTION_TANGENT_OPERATOR)
      .value("PredictionWithTangentOperator",
             IntegrationType::PREDICTION_TANGENT_OPERATOR)
      .value("PREDICTION_SECANT_OPERATOR",
             IntegrationType::PREDICTION_SECANT_OPERATOR)
      .value("PredictionWithSecantOperator",
             IntegrationType::PREDICTION_SECANT_OPERATOR)
      .value("PREDICTION_ELASTIC_OPERATOR",
             IntegrationType::PREDICTION_ELASTIC_OPERATOR)
      .value("PredictionWithElasticOperator",
             IntegrationType::PREDICTION_ELASTIC_OPERATOR)
      .value("INTEGRATION_NO_TANGENT_OPERATOR",
             IntegrationType::INTEGRATION_NO_TANGENT_OPERATOR)
      .value("IntegrationWithoutTangentOperator",
             IntegrationType::INTEGRATION_NO_TANGENT_OPERATOR)
      .value("INTEGRATION_ELASTIC_OPERATOR",
             IntegrationType::INTEGRATION_ELASTIC_OPERATOR)
      .value("IntegrationWithElasticOperator",
             IntegrationType::INTEGRATION_ELASTIC_OPERATOR)
      .value("INTEGRATION_SECANT_OPERATOR",
             IntegrationType::INTEGRATION_SECANT_OPERATOR)
      .value("IntegrationWithSecantOperator",
             IntegrationType::INTEGRATION_SECANT_OPERATOR)
      .value("INTEGRATION_TANGENT_OPERATOR",
             IntegrationType::INTEGRATION_TANGENT_OPERATOR)
      .value("IntegrationWithTangentOperator",
             IntegrationType::INTEGRATION_TANGENT_OPERATOR)
      .value("INTEGRATION_CONSISTENT_TANGENT_OPERATOR",
             IntegrationType::INTEGRATION_CONSISTENT_TANGENT_OPERATOR)
      .value("IntegrationWithConsistentTangentOperator",
             IntegrationType::INTEGRATION_CONSISTENT_TANGENT_OPERATOR);

  pybind11::class_<BehaviourIntegrationOptions>(m,
                                                "BehaviourIntegrationOptions")
      .def(pybind11::init<>())
      .def_readwrite("integration_type",
                     &BehaviourIntegrationOptions::integration_type)
      .def_readwrite("compute_speed_of_sound",
                     &BehaviourIntegrationOptions::compute_speed_of_sound)
      .def_readwrite(
          "use_final_state_as_initial_estimate",
          &BehaviourIntegrationOptions::use_final_state_as_initial_estimate);

  pybind11::class_<BehaviourIntegrationResult>(m, "BehaviourIntegrationResult")
      .def_readonly("exit_status", &BehaviourIntegrationResult::exit_status,
                    "The returned value has the following meaning:\n"
                    "- -1: integration failed for at least one Gauss point\n"
                    "-  0: all integrations succeeded but results are\n "
                    "      unreliable for at least one Gauss point\n"
                    "-  1: integration succeeded and results are reliable.")
      .def_readonly("time_step_increase_factor",
                    &BehaviourIntegrationResult::time_step_increase_factor)
      .def_readonly("n", &BehaviourIntegrationResult::n,
                    "number of the integration point that failed\n"
                    "or number of the last integration point \n"
                    "that reported unreliable results. If no integration\n"
                    "point failed or reported unreliable results, this is\n"
                    "the largest value of the size type (2**64 - 1 on a\n"
                    "64-bit system)")
      .def_property_readonly("error_message",
                             &BehaviourIntegrationResult_getErrorMessage);

  pybind11::class_<MultiThreadedBehaviourIntegrationResult>(
      m, "MultiThreadedBehaviourIntegrationResult")
      .def_readonly("exit_status",
                    &MultiThreadedBehaviourIntegrationResult::exit_status,
                    "The returned value has the following meaning:\n"
                    "- -1: integration failed for at least one Gauss point\n"
                    "-  0: all integrations succeeded but results are\n "
                    "      unreliable for at least one Gauss point\n"
                    "-  1: integration succeeded and results are reliable.")
      .def_readonly("results",
                    &MultiThreadedBehaviourIntegrationResult::results);

  m.def("executeInitializeFunction",
        BehaviourDataView_executeInitializeFunction, "view"_a, "behaviour"_a,
        "name"_a);
  m.def("executeInitializeFunction",
        BehaviourDataView_executeInitializeFunction2, "view"_a, "behaviour"_a,
        "name"_a, "inputs"_a);
  m.def("executeInitializeFunction",
        MaterialDataManager_executeInitializeFunction, "manager"_a, "name"_a);
  m.def("executeInitializeFunction",
        MaterialDataManager_executeInitializeFunction1, "manager"_a, "name"_a,
        "begin"_a, "end"_a);
  m.def("executeInitializeFunction",
        MaterialDataManager_executeInitializeFunction2, "thread_pool"_a,
        "manager"_a, "name"_a);
  m.def("executeInitializeFunction",
        MaterialDataManager_executeInitializeFunction3, "manager"_a, "name"_a,
        "inputs"_a);
  m.def("executeInitializeFunction",
        MaterialDataManager_executeInitializeFunction4, "manager"_a, "name"_a,
        "inputs"_a, "begin"_a, "end"_a);
  m.def("executeInitializeFunction",
        MaterialDataManager_executeInitializeFunction5, "thread_pool"_a,
        "manager"_a, "name"_a, "inputs"_a);

  int (*integrate_ptr2)(MaterialDataManager&, const IntegrationType,
                        const mgis::real, const mgis::size_type,
                        const mgis::size_type) = integrate;
  int (*integrate_ptr3)(mgis::ThreadPool&, MaterialDataManager&,
                        const IntegrationType, const mgis::real) = integrate;
  BehaviourIntegrationResult (*integrate_ptr4)(
      MaterialDataManager&, const BehaviourIntegrationOptions&,
      const mgis::real, const mgis::size_type, const mgis::size_type) =
      integrate;
  MultiThreadedBehaviourIntegrationResult (*integrate_ptr5)(
      mgis::ThreadPool&, MaterialDataManager&,
      const BehaviourIntegrationOptions&, const mgis::real) = integrate;
  BehaviourIntegrationResult (*integrate_ptr6)(
      MaterialDataManager&, const BehaviourIntegrationOptions&,
      const mgis::real) = integrate;
  int (*integrate_debug_ptr2)(MaterialDataManager&, const IntegrationType,
                              const mgis::real, const mgis::size_type,
                              const mgis::size_type) = integrate_debug;
  int (*integrate_debug_ptr3)(mgis::ThreadPool&, MaterialDataManager&,
                              const IntegrationType, const mgis::real) =
      integrate_debug;
  BehaviourIntegrationResult (*integrate_debug_ptr4)(
      MaterialDataManager&, const BehaviourIntegrationOptions&,
      const mgis::real, const mgis::size_type, const mgis::size_type) =
      integrate_debug;
  MultiThreadedBehaviourIntegrationResult (*integrate_debug_ptr5)(
      mgis::ThreadPool&, MaterialDataManager&,
      const BehaviourIntegrationOptions&, const mgis::real) = integrate_debug;
  BehaviourIntegrationResult (*integrate_debug_ptr6)(
      MaterialDataManager&, const BehaviourIntegrationOptions&,
      const mgis::real) = integrate_debug;

  m.def("integrate", &integrateBehaviourData1, "data"_a, "behaviour"_a);
  m.def("integrate", &integrateBehaviourDataView, "view"_a, "behaviour"_a);
  m.def("integrate", &integrateBehaviourData2, "data"_a, "behaviour"_a,
        "options"_a);
  m.def("integrate", &integrateBehaviourDataView2, "view"_a, "behaviour"_a,
        "options"_a);
  m.def("integrate", integrate_ptr2, "manager"_a, "integration_type"_a, "dt"_a,
        "begin"_a, "end"_a);
  m.def("integrate", integrate_ptr3, "thread_pool"_a, "manager"_a,
        "integration_type"_a, "dt"_a);
  m.def("integrate", integrate_ptr4, "manager"_a, "options"_a, "dt"_a,
        "begin"_a, "end"_a);
  m.def("integrate", integrate_ptr5, "thread_pool"_a, "manager"_a, "options"_a,
        "dt"_a);
  m.def("integrate", integrate_ptr6, "manager"_a, "options"_a, "dt"_a);
  m.def("integrate_debug", &integrateDebugBehaviourData1, "data"_a,
        "behaviour"_a);
  m.def("integrate_debug", &integrateDebugBehaviourDataView, "view"_a,
        "behaviour"_a);
  m.def("integrate_debug", integrate_debug_ptr2, "manager"_a,
        "integration_type"_a, "dt"_a, "begin"_a, "end"_a);
  m.def("integrate_debug", integrate_debug_ptr3, "thread_pool"_a, "manager"_a,
        "integration_type"_a, "dt"_a);
  m.def("integrate_debug", integrate_debug_ptr4, "manager"_a, "options"_a,
        "dt"_a, "begin"_a, "end"_a);
  m.def("integrate_debug", integrate_debug_ptr5, "thread_pool"_a, "manager"_a,
        "options"_a, "dt"_a);
  m.def("integrate_debug", integrate_debug_ptr6, "manager"_a, "options"_a,
        "dt"_a);
  m.def("executePostProcessing", BehaviourDataView_executePostProcessing,
        "outputs"_a, "view"_a, "behaviour"_a, "name"_a);
  m.def("executePostProcessing", MaterialDataManager_executePostProcessing,
        "outputs"_a, "manager"_a, "name"_a);
  m.def("executePostProcessing", MaterialDataManager_executePostProcessing2,
        "outputs"_a, "manager"_a, "name"_a, "begin"_a, "end"_a);
  m.def("executePostProcessing", MaterialDataManager_executePostProcessing3,
        "outputs"_a, "thread_pool"_a, "manager"_a, "name"_a);

}  // end of declareIntegrate
