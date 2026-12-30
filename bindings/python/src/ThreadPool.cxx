/*!
 * \file   ThreadPool.cxx
 * \brief
 * \author Thomas Helfer
 * \date   12/11/2018
 * \copyright Copyright (C) 2018-present CEA.
 * Use, modification and distribution are subject
 * to one of the following licences:
 * - GNU Lesser General Public License (LGPL), Version 3.0. (See accompanying
 *   file LICENCE-GNU-LGPL)
 * - CECILL-C,  Version 1.0 (See accompanying files
 *   CeCILL-C_V1-en.txt and CeCILL-C_V1-fr.txt).
 */

#include <pybind11/pybind11.h>
#include "MGIS/ThreadPool.hxx"

void declareThreadPool(pybind11::module_&);

void declareThreadPool(pybind11::module_& m) {
  // a member function pointer is not used, as None would be accepted as the
  // object
  pybind11::class_<mgis::ThreadPool>(m, "ThreadPool")
      .def(pybind11::init<mgis::size_type>())
      .def(
          "getNumberOfThreads",
          [](const mgis::ThreadPool& p) { return p.getNumberOfThreads(); },
          "return the number of threads managed by the pool");
}  // end of declareThreadPool
