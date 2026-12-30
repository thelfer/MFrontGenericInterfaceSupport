/*!
 * \file   bindings/python/src/Behaviour.cxx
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

#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include "MGIS/Python/NumPySupport.hxx"
#include "MGIS/Raise.hxx"
#include "MGIS/Behaviour/Behaviour.hxx"

// forward declaration
void declareBehaviour(pybind11::module_ &);

static void rotate_gradients_in_place_member(
    const mgis::behaviour::Behaviour &b,
    pybind11::object &g,
    pybind11::object &r) {
  // the converted array must outlive the span
  const auto a = mgis::python::mgis_convert_to_mutable_array(g);
  mgis::behaviour::rotateGradients(mgis::python::mgis_convert_to_span(a), b,
                                   mgis::python::mgis_convert_to_span(r));
}  // end of rotate_gradients_in_place_member

static void rotate_gradients_in_place(pybind11::object &g,
                                      const mgis::behaviour::Behaviour &b,
                                      pybind11::object &r) {
  // the converted array must outlive the span
  const auto a = mgis::python::mgis_convert_to_mutable_array(g);
  mgis::behaviour::rotateGradients(mgis::python::mgis_convert_to_span(a), b,
                                   mgis::python::mgis_convert_to_span(r));
}  // end of rotate_gradients_in_place

static void rotate_gradients_out_of_place_member(
    const mgis::behaviour::Behaviour &b,
    pybind11::object &mg,
    pybind11::object &gg,
    pybind11::object &r) {
  // the converted array must outlive the span
  const auto a = mgis::python::mgis_convert_to_mutable_array(mg);
  mgis::behaviour::rotateGradients(mgis::python::mgis_convert_to_span(a), b,
                                   mgis::python::mgis_convert_to_span(gg),
                                   mgis::python::mgis_convert_to_span(r));
}  // end of rotate_gradients_out_of_place_member

static void rotate_gradients_out_of_place(pybind11::object &mg,
                                          const mgis::behaviour::Behaviour &b,
                                          pybind11::object &gg,
                                          pybind11::object &r) {
  // the converted array must outlive the span
  const auto a = mgis::python::mgis_convert_to_mutable_array(mg);
  mgis::behaviour::rotateGradients(mgis::python::mgis_convert_to_span(a), b,
                                   mgis::python::mgis_convert_to_span(gg),
                                   mgis::python::mgis_convert_to_span(r));
}  // end of rotate_gradients_out_of_place

static void rotate_thermodynamic_forces_in_place_member(
    const mgis::behaviour::Behaviour &b,
    pybind11::object &g,
    pybind11::object &r) {
  // the converted array must outlive the span
  const auto a = mgis::python::mgis_convert_to_mutable_array(g);
  mgis::behaviour::rotateThermodynamicForces(
      mgis::python::mgis_convert_to_span(a), b,
      mgis::python::mgis_convert_to_span(r));
}  // end of rotate_thermodynamic_forces_in_place_member

static void rotate_thermodynamic_forces_in_place(
    pybind11::object &g,
    const mgis::behaviour::Behaviour &b,
    pybind11::object &r) {
  // the converted array must outlive the span
  const auto a = mgis::python::mgis_convert_to_mutable_array(g);
  mgis::behaviour::rotateThermodynamicForces(
      mgis::python::mgis_convert_to_span(a), b,
      mgis::python::mgis_convert_to_span(r));
}  // end of rotate_thermodynamic_forces_in_place

static void rotate_thermodynamic_forces_out_of_place_member(
    const mgis::behaviour::Behaviour &b,
    pybind11::object &mg,
    pybind11::object &gg,
    pybind11::object &r) {
  // the converted array must outlive the span
  const auto a = mgis::python::mgis_convert_to_mutable_array(mg);
  mgis::behaviour::rotateThermodynamicForces(
      mgis::python::mgis_convert_to_span(a), b,
      mgis::python::mgis_convert_to_span(gg),
      mgis::python::mgis_convert_to_span(r));
}  // end of rotate_thermodynamic_forces_out_of_place_member

static void rotate_thermodynamic_forces_out_of_place(
    pybind11::object &mg,
    const mgis::behaviour::Behaviour &b,
    pybind11::object &gg,
    pybind11::object &r) {
  // the converted array must outlive the span
  const auto a = mgis::python::mgis_convert_to_mutable_array(mg);
  mgis::behaviour::rotateThermodynamicForces(
      mgis::python::mgis_convert_to_span(a), b,
      mgis::python::mgis_convert_to_span(gg),
      mgis::python::mgis_convert_to_span(r));
}  // end of rotate_thermodynamic_forces_out_of_place

static void rotate_tangent_operator_blocks_in_place_member(
    const mgis::behaviour::Behaviour &b,
    pybind11::object &g,
    pybind11::object &r) {
  // the converted array must outlive the span
  const auto a = mgis::python::mgis_convert_to_mutable_array(g);
  mgis::behaviour::rotateTangentOperatorBlocks(
      mgis::python::mgis_convert_to_span(a), b,
      mgis::python::mgis_convert_to_span(r));
}  // end of rotate_tangent_operator_blocks_in_place_member

static void rotate_tangent_operator_blocks_in_place(
    pybind11::object &g,
    const mgis::behaviour::Behaviour &b,
    pybind11::object &r) {
  // the converted array must outlive the span
  const auto a = mgis::python::mgis_convert_to_mutable_array(g);
  mgis::behaviour::rotateTangentOperatorBlocks(
      mgis::python::mgis_convert_to_span(a), b,
      mgis::python::mgis_convert_to_span(r));
}  // end of rotate_tangent_operator_blocks_in_place

static void rotate_tangent_operator_blocks_out_of_place_member(
    const mgis::behaviour::Behaviour &b,
    pybind11::object &mg,
    pybind11::object &gg,
    pybind11::object &r) {
  // the converted array must outlive the span
  const auto a = mgis::python::mgis_convert_to_mutable_array(mg);
  mgis::behaviour::rotateTangentOperatorBlocks(
      mgis::python::mgis_convert_to_span(a), b,
      mgis::python::mgis_convert_to_span(gg),
      mgis::python::mgis_convert_to_span(r));
}  // end of rotate_tangent_operator_blocks_out_of_place_member

static void rotate_tangent_operator_blocks_out_of_place(
    pybind11::object &mg,
    const mgis::behaviour::Behaviour &b,
    pybind11::object &gg,
    pybind11::object &r) {
  // the converted array must outlive the span
  const auto a = mgis::python::mgis_convert_to_mutable_array(mg);
  mgis::behaviour::rotateTangentOperatorBlocks(
      mgis::python::mgis_convert_to_span(a), b,
      mgis::python::mgis_convert_to_span(gg),
      mgis::python::mgis_convert_to_span(r));
}  // end of rotate_tangent_operator_blocks_out_of_place

static std::vector<std::string> Behaviour_getInitializeFunctionsNames(
    const mgis::behaviour::Behaviour &b) {
  auto names = std::vector<std::string>{};
  for (const auto &ifct : b.initialize_functions) {
    names.push_back(ifct.first);
  }
  return names;
}  // edn of Behaviour_getInitializeFunctionsNames

static std::vector<mgis::behaviour::Variable>
Behaviour_getInitializeFunctionInputs(const mgis::behaviour::Behaviour &b,
                                      const std::string &n) {
  const auto p = b.initialize_functions.find(n);
  if (p == b.initialize_functions.end()) {
    mgis::raise(
        "getInitializeFunctionInputs: "
        "no initialize function named '" +
        n + "'");
  }
  return p->second.inputs;
}  // end of Behaviour_getInitializeFunctionInputs

static std::vector<std::string> Behaviour_getPostProcessingsNames(
    const mgis::behaviour::Behaviour &b) {
  auto names = std::vector<std::string>{};
  for (const auto &p : b.postprocessings) {
    names.push_back(p.first);
  }
  return names;
}  // edn of Behaviour_getPostProcessingsNames

static std::vector<mgis::behaviour::Variable>
Behaviour_getPostProcessingOutputs(const mgis::behaviour::Behaviour &b,
                                   const std::string &n) {
  const auto p = b.postprocessings.find(n);
  if (p == b.postprocessings.end()) {
    mgis::raise(
        "getPostProcessingOutputs: "
        "no post-processing named '" +
        n + "'");
  }
  return p->second.outputs;
}  // end of Behaviour_getPostProcessingOutputs

static mgis::behaviour::Behaviour Behaviour_loadFromDatabase(
    const std::string &n,
    const mgis::behaviour::Hypothesis h,
    const std::optional<std::string> &m) {
  return mgis::behaviour::loadFromDatabase(
      {.name = n, .hypothesis = h, .material = m});
}  // end of Behaviour_loadFromDatabase

static mgis::behaviour::Behaviour Behaviour_loadFromDatabase2(
    const mgis::behaviour::FiniteStrainBehaviourOptions& o,
    const std::string& n,
    const mgis::behaviour::Hypothesis h,
    const std::optional<std::string>& m) {
  return mgis::behaviour::loadFromDatabase(
      o, {.name = n, .hypothesis = h, .material = m});
}  // end of Behaviour_loadFromDatabase2

static pybind11::array_t<double> Behaviour_allocateInitializeFunctionVariables(
    const mgis::behaviour::Behaviour &b, const std::string &n) {
  const auto v = mgis::behaviour::allocateInitializeFunctionVariables(b, n);
  return pybind11::array_t<double>(static_cast<pybind11::ssize_t>(v.size()),
                                   v.data());
}  // end of Behaviour_allocateInitializeFunctionVariables

static pybind11::array_t<double> Behaviour_allocatePostProcessingVariables(
    const mgis::behaviour::Behaviour &b, const std::string &n) {
  const auto v = mgis::behaviour::allocatePostProcessingVariables(b, n);
  return pybind11::array_t<double>(static_cast<pybind11::ssize_t>(v.size()),
                                   v.data());
}  // end of Behaviour_allocatePostProcessingVariables

void declareBehaviour(pybind11::module_ &m) {
  using namespace pybind11::literals;
  using mgis::behaviour::Behaviour;
  using mgis::behaviour::BehaviourDescription;
  using mgis::behaviour::FiniteStrainBehaviourOptions;
  using mgis::behaviour::Hypothesis;
  Behaviour (*load_ptr)(const std::string &, const std::string &,
                        const Hypothesis) = &mgis::behaviour::load;
  Behaviour (*load_ptr2)(const FiniteStrainBehaviourOptions &,
                         const std::string &, const std::string &,
                         const Hypothesis) = &mgis::behaviour::load;
  void (*setParameter1)(const Behaviour &, const std::string &, const double) =
      &mgis::behaviour::setParameter;
  void (*setParameter2)(const Behaviour &, const std::string &, const int) =
      &mgis::behaviour::setParameter;
  void (*setParameter3)(const Behaviour &, const std::string &,
                        const unsigned short) = &mgis::behaviour::setParameter;
  // wrapping the FiniteStrainBehaviourOptions::StressMeasure enum
  pybind11::enum_<FiniteStrainBehaviourOptions::StressMeasure>(
      m, "FiniteStrainBehaviourOptionsStressMeasure")
      .value("CAUCHY", FiniteStrainBehaviourOptions::CAUCHY)
      .value("PK1", FiniteStrainBehaviourOptions::PK1)
      .value("PK2", FiniteStrainBehaviourOptions::PK2);
  // wrapping the FiniteStrainBehaviourOptions::TangentOperator enum
  pybind11::enum_<FiniteStrainBehaviourOptions::TangentOperator>(
      m, "FiniteStrainBehaviourOptionsTangentOperator")
      .value("DSIG_DF", FiniteStrainBehaviourOptions::DSIG_DF)
      .value("DCAUCHY_DF", FiniteStrainBehaviourOptions::DSIG_DF)
      .value("DPK1_DF", FiniteStrainBehaviourOptions::DPK1_DF)
      .value("DS_DEGL", FiniteStrainBehaviourOptions::DS_DEGL)
      .value("DTAU_DDF", FiniteStrainBehaviourOptions::DTAU_DDF);
  // wrapping the FiniteStrainBehaviourOptions class
  pybind11::class_<FiniteStrainBehaviourOptions>(m,
                                                 "FiniteStrainBehaviourOptions")
      .def(pybind11::init<>())
      .def_readwrite("stress_measure",
                     &FiniteStrainBehaviourOptions::stress_measure,
                     "defines the stress measure")
      .def_readwrite("tangent_operator",
                     &FiniteStrainBehaviourOptions::tangent_operator,
                     "defines the tangent operator");
  // wrapping the Behaviour class
  pybind11::class_<Behaviour, BehaviourDescription>(m, "Behaviour")
      // pybind11::class_<Behaviour>("Behaviour")
      .def("getInitializeFunctionsNames", Behaviour_getInitializeFunctionsNames)
      .def("getInitializeFunctionInputs", Behaviour_getInitializeFunctionInputs,
           "name"_a)
      .def("getPostProcessingsNames", Behaviour_getPostProcessingsNames)
      .def("getPostProcessingOutputs", Behaviour_getPostProcessingOutputs,
           "name"_a)
      .def("setParameter", setParameter1, "name"_a, "value"_a)
      .def("setIntegerParameter", setParameter2, "name"_a, "value"_a)
      .def("setUnsignedShortParameter", setParameter3, "name"_a, "value"_a)
      .def("rotateGradients", rotate_gradients_in_place_member, "gradients"_a,
           "rotation_matrix"_a)
      .def("rotateGradients", rotate_gradients_out_of_place_member,
           "material_frame_gradients"_a, "global_frame_gradients"_a,
           "rotation_matrix"_a)
      .def("rotateThermodynamicForces",
           rotate_thermodynamic_forces_in_place_member,
           "thermodynamic_forces"_a, "rotation_matrix"_a)
      .def("rotateThermodynamicForces",
           rotate_thermodynamic_forces_out_of_place_member,
           "global_frame_thermodynamic_forces"_a,
           "material_frame_thermodynamic_forces"_a, "rotation_matrix"_a)
      .def("rotateTangentOperatorBlocks",
           rotate_tangent_operator_blocks_in_place_member,
           "tangent_operator_blocks"_a, "rotation_matrix"_a)
      .def("rotateTangentOperatorBlocks",
           rotate_tangent_operator_blocks_out_of_place_member,
           "global_frame_tangent_operator_blocks"_a,
           "material_frame_tangent_operator_blocks"_a, "rotation_matrix"_a);
  // wrapping free functions
  m.def("rotateGradients", rotate_gradients_in_place, "gradients"_a,
        "behaviour"_a, "rotation_matrix"_a);
  m.def("rotateGradients", rotate_gradients_out_of_place,
        "material_frame_gradients"_a, "behaviour"_a, "global_frame_gradients"_a,
        "rotation_matrix"_a);
  m.def("rotateThermodynamicForces", rotate_thermodynamic_forces_in_place,
        "thermodynamic_forces"_a, "behaviour"_a, "rotation_matrix"_a);
  m.def("rotateThermodynamicForces", rotate_thermodynamic_forces_out_of_place,
        "global_frame_thermodynamic_forces"_a, "behaviour"_a,
        "material_frame_thermodynamic_forces"_a, "rotation_matrix"_a);
  m.def("rotateTangentOperatorBlocks", rotate_tangent_operator_blocks_in_place,
        "tangent_operator_blocks"_a, "behaviour"_a, "rotation_matrix"_a);
  m.def("rotateTangentOperatorBlocks",
        rotate_tangent_operator_blocks_out_of_place,
        "global_frame_tangent_operator_blocks"_a, "behaviour"_a,
        "material_frame_tangent_operator_blocks"_a, "rotation_matrix"_a);

  m.def("load", load_ptr, "library"_a, "behaviour"_a, "hypothesis"_a);
  m.def("load", load_ptr2, "options"_a, "library"_a, "behaviour"_a,
        "hypothesis"_a);
  m.def("loadFromDatabase", Behaviour_loadFromDatabase, "name"_a,
        "hypothesis"_a, "material"_a = std::optional<std::string>{});
  m.def("loadFromDatabase", Behaviour_loadFromDatabase2, "options"_a, "name"_a,
        "hypothesis"_a, "material"_a = std::optional<std::string>{});

  m.def("setParameter", setParameter1, "behaviour"_a, "name"_a, "value"_a);
  m.def("setIntegerParameter", setParameter2, "behaviour"_a, "name"_a,
        "value"_a);
  m.def("setUnsignedShortParameter", setParameter3, "behaviour"_a, "name"_a,
        "value"_a);

  m.def(
      "getInitializeFunctionVariablesArraySize",
      [](const Behaviour &b, const std::string &n) {
        return mgis::behaviour::getInitializeFunctionVariablesArraySize(b, n);
      },
      "return the size of an array able to hold the inputs of the given "
      "initialize function for one integration point");
  m.def("allocateInitializeFunctionVariables",
        &Behaviour_allocateInitializeFunctionVariables,
        "return an array able to hold the inputs of the given initialize "
        "function for one integration point");
  m.def(
      "getPostProcessingVariablesArraySize",
      [](const Behaviour &b, const std::string &n) {
        return mgis::behaviour::getPostProcessingVariablesArraySize(b, n);
      },
      "return the size of an array able to hold the results of the given "
      "post-processing for one integration point");
  m.def("allocatePostProcessingVariables",
        &Behaviour_allocatePostProcessingVariables,
        "return an array able to hold the results of the given "
        "post-processing for one integration point");

}  // end of declareBehaviour
