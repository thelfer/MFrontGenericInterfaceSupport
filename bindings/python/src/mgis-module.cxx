/*!
 * \file   bindings/python/src/mgis-module.cxx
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

void declareContext(pybind11::module_&);
void declareVerbosityLevel(pybind11::module_&);
void declareThreadPool(pybind11::module_&);
#ifdef MGIS_HAVE_TFEL
void declareDatabase(pybind11::module_&);
#endif /* MGIS_HAVE_TFEL */

PYBIND11_MODULE(_mgis, m) {
  declareContext(m);
  declareVerbosityLevel(m);
  declareThreadPool(m);
#ifdef MGIS_HAVE_TFEL
  declareDatabase(m);
#endif /* MGIS_HAVE_TFEL */
}  // end of module behaviour
