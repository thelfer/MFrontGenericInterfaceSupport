/*!
 * \file   BehaviourDataView.cxx
 * \brief
 * \author Thomas Helfer
 * \date   08/11/2018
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
#include "MGIS/Python/BehaviourDataView.hxx"

void declareBehaviourDataView(pybind11::module_&);

void declareBehaviourDataView(pybind11::module_& m) {
  using mgis::python::BehaviourDataView;
  // exporting the BehaviourData class
  pybind11::class_<BehaviourDataView>(m, "BehaviourDataView");
}  // end of declareBehaviourData
