/*!
 * \file   bindings/python/src/MaterialProperty.cxx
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

#include <iterator>
#include <algorithm>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include "MGIS/Raise.hxx"
#include "MGIS/MaterialProperty/MaterialProperty.hxx"

void declareMaterialProperty(pybind11::module_&);

/*!
 * \return the value of a material property
 * \param[in] mp: material property
 * \param[in] args: values of the inputs
 */
static mgis::real MaterialProperty_call(
    const mgis::material_property::MaterialProperty& mp,
    const std::vector<mgis::real>& args) {
  if (mp.fct == nullptr) {
    mgis::raise("the material property '" + mp.material_property +
                "' can't be evaluated at one point (the library only "
                "provides functions of batches of points)");
  }
  auto s = mgis::material_property::OutputStatus{};
  const auto r =
      mp.fct(&s, args.data(), static_cast<mgis::size_type>(args.size()),
             MGIS_MATERIALPROPERTY_NONE_POLICY);
  if (s.status < 0) {
    // the message may fill the buffer and be truncated inside a character
    const auto e = std::find(std::begin(s.msg), std::end(s.msg), '\0');
    const auto msg =
        pybind11::bytes("the evaluation of the material property '" +
                        mp.material_property +
                        "' failed: " + std::string(std::begin(s.msg), e))
            .attr("decode")("utf-8", "replace");
    PyErr_SetObject(PyExc_RuntimeError, msg.ptr());
    throw pybind11::error_already_set();
  }
  return r;
}  // end of MaterialProperty_call

void declareMaterialProperty(pybind11::module_& m) {
  using namespace pybind11::literals;
  using mgis::material_property::MaterialProperty;
  // wrapping the MaterialProperty class
  pybind11::class_<MaterialProperty>(m, "MaterialProperty")
      .def_readonly(
          "library", &MaterialProperty::library,
          "name of the library in which the material property is implemented")
      .def_readonly("material_property", &MaterialProperty::material_property,
                    "name of the material property")
      .def_readonly("source", &MaterialProperty::source,
                    "name of the `MFront` source file")
      .def_readonly("tfel_version", &MaterialProperty::tfel_version,
                    "version of TFEL used to generate the material property")
      .def_readonly("unit_system", &MaterialProperty::unit_system,
                    "unit system used by the material property")
      .def_readonly("output", &MaterialProperty::output,
                    "output of the material property")
      .def_readonly("inputs", &MaterialProperty::inputs,
                    "inputs of the material property")
      .def_readonly("mfront_interface", &MaterialProperty::mfront_interface,
                    "interface of `MFront` used to generate the material "
                    "property")
      .def_readonly("batch_api_version", &MaterialProperty::batch_api_version,
                    "version of the functions of batches of points")
      .def_readonly("backend", &MaterialProperty::backend,
                    "backend of the library")
      .def_readonly("memory_space", &MaterialProperty::memory_space,
                    "memory space of the computations")
      .def_readonly("execution_policy", &MaterialProperty::execution_policy,
                    "identifier of the execution policy expected by the "
                    "library")
      .def("__call__", &MaterialProperty_call,
           "evaluate the material property for the given values of its "
           "inputs, in the order of `inputs`. No out of bounds policy is "
           "applied. An exception is raised if the evaluation fails.");
  // wrapping free functions
  m.def("load", mgis::material_property::load, "library"_a, "name"_a);
  m.def("isGenericParallelMaterialProperty",
        mgis::material_property::isGenericParallelMaterialProperty,
        "material_property"_a);

}  // end of declareMaterialProperty
