/*!
 * \file   bindings/python/src/BehaviourData.cxx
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
#include "MGIS/Python/BehaviourDataView.hxx"
#include "MGIS/Behaviour/Behaviour.hxx"
#include "MGIS/Behaviour/BehaviourData.hxx"

void declareBehaviourData(pybind11::module_& m);

static pybind11::object BehaviourData_getK(pybind11::object self) {
  auto& d = self.cast<mgis::behaviour::BehaviourData&>();
  if (d.s0.b.to_blocks.size() == 1u) {
    const auto nc =
        getVariableSize(d.s0.b.to_blocks.front().second, d.s0.b.hypothesis);
    return mgis::python::wrapInNumPyArray(d.K, nc, self);
  }
  return mgis::python::wrapInNumPyArray(d.K, self);
}  // end of MaterialStateManager_getK

static pybind11::str BehaviourData_getErrorMessage(
    const mgis::behaviour::BehaviourData& d) {
  if (d.error_message == nullptr) {
    return {};
  }
  // a truncated message may end in the middle of a multibyte character
  return pybind11::bytes(d.error_message).attr("decode")("utf-8", "replace");
}  // end of BehaviourData_getErrorMessage

void declareBehaviourData(pybind11::module_& m) {
  using namespace pybind11::literals;
  using mgis::behaviour::Behaviour;
  using mgis::behaviour::BehaviourData;
  // pointers to free functions to disambiguate the function resolution
  void (*ptr_update)(BehaviourData&) = &mgis::behaviour::update;
  void (*ptr_revert)(BehaviourData&) = &mgis::behaviour::revert;
  // exporting the BehaviourData class
  pybind11::class_<BehaviourData>(m, "BehaviourData")
      .def(pybind11::init<const Behaviour&>(), pybind11::keep_alive<1, 2>())
      .def_readwrite("dt", &BehaviourData::dt)
      .def_readwrite("rdt", &BehaviourData::rdt)
      .def_property_readonly("error_message", &BehaviourData_getErrorMessage,
                             "message written by the behaviour when the\n"
                             "integration fails (only meaningful if the\n"
                             "last integration returned -1)")
      .def_readonly("s0", &BehaviourData::s0)
      .def_readonly("s1", &BehaviourData::s1)
      .def_property_readonly("K", &BehaviourData_getK)
      .def_readonly("speed_of_sound", &BehaviourData::speed_of_sound)
      .def("update", ptr_update)
      .def("revert", ptr_revert);
  // free functions
  // free functions
  m.def("update", ptr_update, "data"_a);
  m.def("revert", ptr_revert, "data"_a);
  // the view holds the python object of the behaviour data
  m.def("make_view", [](BehaviourData& d) {
    return mgis::python::BehaviourDataView{
        {mgis::behaviour::make_view(d)},
        pybind11::cast(&d, pybind11::return_value_policy::reference)};
  }, "data"_a);
}  // end of declareBehaviourData
