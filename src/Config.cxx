/*!
 * \file   Config.cxx
 * \brief
 * \author Thomas Helfer
 * \date   21/09/2026
 * \copyright Copyright (C) 2018-present CEA.
 * Use, modification and distribution are subject
 * to one of the following licences:
 * - GNU Lesser General Public License (LGPL), Version 3.0. (See accompanying
 *   file LICENCE-GNU-LGPL)
 * - CECILL-C,  Version 1.0 (See accompanying files
 *   CeCILL-C_V1-en.txt and CeCILL-C_V1-fr.txt).
 */

#include <cstdlib>
#include <iostream>
#include <exception>
#include "MGIS/Config.hxx"

namespace mgis::internal {

  static TerminateHandler& getTerminateHandler() MGIS_NOEXCEPT {
    static TerminateHandler h = +[](std::string_view msg) {
      std::cerr << "mgis default terminate handler called\n"  //
                << msg << '\n';
      std::terminate();
    };
    return h;
  }  // end of getTerminateHandler

}  // end of namespace mgis::internal

namespace mgis {

  void setTerminateHandler(const TerminateHandler h) MGIS_NOEXCEPT {
    if (h == nullptr) {
      return;
    }
    ::mgis::internal::getTerminateHandler() = h;
  }  // end of setTerminateHandler

  void terminate(std::string_view msg) {
    ::mgis::internal::getTerminateHandler()(msg);
    std::abort();  // just in case the handler returns
  }                // end of terminate

  void abort(std::string_view msg) { ::mgis::terminate(msg); }  // end of abort

}  // end of namespace mgis
