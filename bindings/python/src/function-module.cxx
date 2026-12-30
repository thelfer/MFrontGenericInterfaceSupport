/*!
 * \file   bindings/python/src/function-module.cxx
 * \brief
 * \author Thomas Helfer
 * \date   18/11/2025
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
void declareFunction(pybind11::module_&);

PYBIND11_MODULE(function, m) {
  // the numpy support of pybind11 is initialized here (see the behaviour
  // module)
  [[maybe_unused]] const auto a = pybind11::array_t<double>{};
  declareFunction(m);
}  // end of module function
