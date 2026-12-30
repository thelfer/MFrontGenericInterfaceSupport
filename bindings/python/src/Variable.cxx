/*!
 * \file   Variable.cxx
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
#include "MGIS/Raise.hxx"
#include "MGIS/Behaviour/Variable.hxx"

static const char* Variable_getType(const mgis::behaviour::Variable& v) {
  using mgis::behaviour::Variable;
  switch (v.type) {
    case Variable::SCALAR:
      return "Scalar";
    case Variable::VECTOR:
      return "Vector";
    case Variable::VECTOR_1D:
      return "Vector1D";
    case Variable::VECTOR_2D:
      return "Vector2D";
    case Variable::VECTOR_3D:
      return "Vector3D";
    case Variable::STENSOR:
      return "Stensor";
    case Variable::STENSOR_1D:
      return "Stensor1D";
    case Variable::STENSOR_2D:
      return "Stensor2D";
    case Variable::STENSOR_3D:
      return "Stensor3D";
    case Variable::TENSOR:
      return "Tensor";
    case Variable::TENSOR_1D:
      return "Tensor1D";
    case Variable::TENSOR_2D:
      return "Tensor2D";
    case Variable::TENSOR_3D:
      return "Tensor3D";
    case Variable::HIGHER_ORDER_TENSOR:
      return "HigherOrderTensor";
    case Variable::ARRAY:
      return "Array";
    default:
      mgis::raise("Variable_getType: unsupported type");
  }
  return "";
}  // end of Variable_getType

// mgis::string_view is not exposed
static mgis::size_type getVariableOffsetByString(
    const std::vector<mgis::behaviour::Variable>& vs,
    const std::string& n,
    const mgis::behaviour::Hypothesis h) {
  return mgis::behaviour::getVariableOffset(vs, n, h);
}  // getVariableOffsetByString

// mgis::string_view is not exposed
static const mgis::behaviour::Variable& getVariableByString(
    const std::vector<mgis::behaviour::Variable>& vs, const std::string& n) {
  return mgis::behaviour::getVariable(vs, n);
}  // getVariableByString

// mgis::string_view is not exposed
static mgis::size_type getVariableSizeByString(
    const std::vector<mgis::behaviour::Variable>& vs,
    const std::string& n,
    const mgis::behaviour::Hypothesis h) {
  return mgis::behaviour::getVariableSize(mgis::behaviour::getVariable(vs, n),
                                          h);
}  // getVariableSizeByString

// forward declaration
void declareVariable(pybind11::module_&);

void declareVariable(pybind11::module_& m) {
  using namespace pybind11::literals;
  using mgis::behaviour::Variable;
  // wrapping the Variable::Type enum
  pybind11::enum_<Variable::Type>(m, "VariableType")
      .value("Scalar", Variable::SCALAR)
      .value("SCALAR", Variable::SCALAR)
      .value("Vector", Variable::VECTOR)
      .value("Vector1D", Variable::VECTOR_1D)
      .value("Vector2D", Variable::VECTOR_2D)
      .value("Vector3D", Variable::VECTOR_3D)
      .value("VECTOR", Variable::VECTOR)
      .value("VECTOR1D", Variable::VECTOR_1D)
      .value("VECTOR2D", Variable::VECTOR_2D)
      .value("VECTOR3D", Variable::VECTOR_3D)
      .value("Stensor", Variable::STENSOR)
      .value("Stensor1D", Variable::STENSOR_1D)
      .value("Stensor2D", Variable::STENSOR_2D)
      .value("Stensor3D", Variable::STENSOR_3D)
      .value("STENSOR", Variable::STENSOR)
      .value("STENSOR1D", Variable::STENSOR_1D)
      .value("STENSOR2D", Variable::STENSOR_2D)
      .value("STENSOR3D", Variable::STENSOR_3D)
      .value("Tensor", Variable::TENSOR)
      .value("Tensor1D", Variable::TENSOR_1D)
      .value("Tensor2D", Variable::TENSOR_2D)
      .value("Tensor3D", Variable::TENSOR_3D)
      .value("TENSOR", Variable::TENSOR)
      .value("TENSOR1D", Variable::TENSOR_1D)
      .value("TENSOR2D", Variable::TENSOR_2D)
      .value("TENSOR3D", Variable::TENSOR_3D)
      .value("HIGHER_ORDER_TENSOR", Variable::HIGHER_ORDER_TENSOR)
      .value("HigherOrderTensor", Variable::HIGHER_ORDER_TENSOR)
      .value("ARRAY", Variable::ARRAY)
      .value("Array", Variable::ARRAY);
  // wrapping the Variable class
  pybind11::class_<Variable>(m, "Variable")
      .def_readonly("name", &Variable::name, "the name of the variable")
      .def_readonly("type", &Variable::type, "the type of the variable.")
      .def_readonly("type_identifier", &Variable::type_identifier,
                    "identifier of the type of the variable")
      .def("getType", Variable_getType,
           "the type of the variable. "
           "Possible values are `Scalar`, `Vector`, `Vector1D`, `Vector2D`, "
           "`Vector3D`, `Stensor`, `Stensor1D`, `Stensor2D`, `Stensor3D`, "
           "`Tensor`, `Tensor1D`, `Tensor2D`, `Tensor3D`, `HigherOrderTensor` "
           "and `Array`");
  // free functions
  m.def("getVariable", getVariableByString, "variables"_a, "name"_a,
        pybind11::return_value_policy::copy);
  m.def("getVariableSize",
        pybind11::overload_cast<const Variable&,
                                const mgis::behaviour::Hypothesis>(
            &mgis::behaviour::getVariableSize),
        "variable"_a, "hypothesis"_a);
  m.def("getVariableSize", getVariableSizeByString, "variables"_a, "name"_a,
        "hypothesis"_a);
  m.def("getArraySize",
        pybind11::overload_cast<const std::vector<Variable>&,
                                const mgis::behaviour::Hypothesis>(
            &mgis::behaviour::getArraySize),
        "variables"_a, "hypothesis"_a);
  m.def("getVariableOffset", getVariableOffsetByString, "variables"_a, "name"_a,
        "hypothesis"_a);
  m.def("getVariableTypeSymbolicRepresentation",
        &mgis::behaviour::getVariableTypeSymbolicRepresentation, "type"_a);

}  // end of declareVariable
