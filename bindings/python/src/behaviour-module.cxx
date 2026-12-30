/*!
 * \file   bindings/python/src/behaviour-module.cxx
 * \brief
 * \author Thomas Helfer
 * \date   31/10/2018
 * \copyright Copyright (C) 2018-present CEA.
 * Use, modification and distribution are subject
 * to one of the following licences:
 * - GNU Lesser General Public License (LGPL), Version 3.0. (See accompanying
 *   file LICENCE-GNU-LGPL)
 * - CECILL-C,  Version 1.0 (See accompanying files
 *   CeCILL-C_V1-en.txt and CeCILL-C_V1-fr.txt).
 */

#include <pybind11/pybind11.h>
#include <pybind11/numpy.h>

// forward declarations
void declareHypothesis(pybind11::module_&);
void declareVariable(pybind11::module_&);
void declareBehaviour(pybind11::module_&);
void declareBehaviourDescription(pybind11::module_&);
void declareState(pybind11::module_&);
void declareBehaviourData(pybind11::module_&);
void declareBehaviourDataView(pybind11::module_&);
void declareMaterialDataManager(pybind11::module_&);
void declareMaterialStateManager(pybind11::module_&);
void declareIntegrate(pybind11::module_&);
void declareFiniteStrainSupport(pybind11::module_&);

PYBIND11_MODULE(behaviour, m) {
  // the numpy support of pybind11 is initialized here: before pybind11 2.12,
  // its initialization by the first use of an array may hang if several
  // python threads trigger it
  [[maybe_unused]] const auto a = pybind11::array_t<double>{};
  declareHypothesis(m);
  declareVariable(m);
  declareBehaviourDescription(m);
  declareBehaviour(m);
  declareState(m);
  // a class shall be declared before the functions and the classes using it,
  // so that it appears by its python name in their signatures
  declareBehaviourDataView(m);
  declareBehaviourData(m);
  declareMaterialStateManager(m);
  declareMaterialDataManager(m);
  declareIntegrate(m);
  declareFiniteStrainSupport(m);
}  // end of module behaviour
