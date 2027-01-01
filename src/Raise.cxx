/*!
 * \file   src/Raise.cxx
 * \brief
 * \author Thomas Helfer
 * \date   02/04/2021
 * \copyright Copyright (C) 2018-present CEA.
 * Use, modification and distribution are subject
 * to one of the following licences:
 * - GNU Lesser General Public License (LGPL), Version 3.0. (See accompanying
 *   file LICENCE-GNU-LGPL)
 * - CECILL-C,  Version 1.0 (See accompanying files
 *   CeCILL-C_V1-en.txt and CeCILL-C_V1-fr.txt).
 */

#include "MGIS/Raise.hxx"

namespace mgis {

  static ExceptionHandler& getInternalExceptionHandler() {
    static ExceptionHandler h = nullptr;
    return h;
  }  // end of getInternalExceptionHandlerPointer

  void setExceptionHandler(ExceptionHandler h) {
    getInternalExceptionHandler() = h;
  }  // end of setExceptionHandler

  ExceptionHandler getExceptionHandler() {
    return getInternalExceptionHandler();
  }  // end of getExceptionHandler

}  // end of namespace mgis
