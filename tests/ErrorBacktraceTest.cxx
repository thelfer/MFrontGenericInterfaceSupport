/*!
 * \file   tests/ErrorBacktraceTest.cxx
 * \brief  This file contains unit tests of the `ErrorBacktrace` class
 * \author Thomas Helfer
 * \date   07/05/2025
 * \copyright Copyright (C) 2018-present CEA.
 * Use, modification and distribution are subject
 * to one of the following licences:
 * - GNU Lesser General Public License (LGPL), Version 3.0. (See accompanying
 *   file LICENCE-GNU-LGPL)
 * - CECILL-C,  Version 1.0 (See accompanying files
 *   CeCILL-C_V1-en.txt and CeCILL-C_V1-fr.txt).
 */

#include <utility>
#include <string_view>
#include "MGIS/Raise.hxx"
#include "MGIS/ErrorBacktrace.hxx"

#ifndef MGIS_USE_EXCEPTIONS_FOR_ERROR_REPORTING

namespace mgis::internal {

  static void processNext(){};

  static bool f3(ErrorBacktrace &e) {
    return e.registerErrorMessage("invalid call");
  }

  static bool f2(ErrorBacktrace &e) {
    if (!f3(e)) {
      // f2 fails, but we don't have any more information
      // to add, so we just return
      return false;
    }
    processNext();
    return true;
  }

  static bool f1(ErrorBacktrace &e) {
    if (!f2(e)) {
      return e.registerErrorMessage("invalid call to f2");
    }
    return true;
  }

  static std::optional<std::unique_ptr<int>> f4(ErrorBacktrace &e) {
    return e.registerErrorMessage<std::optional<std::unique_ptr<int>>>(
        "using explicit return type, because of std::optional permissive "
        "constructor would not allow to use InvalidResult");
  }

}  // end of namespace mgis::internal

#endif /* MGIS_USE_EXCEPTIONS_FOR_ERROR_REPORTING */

int main() {
  using namespace mgis;
#ifndef MGIS_USE_EXCEPTIONS_FOR_ERROR_REPORTING
  auto expect_true = [](const bool b) {
    if (!b) {
      std::exit(-1);
    }
  };
  auto expect_false = [expect_true](const bool b) { expect_true(!b); };
  auto expect_eq = [expect_true](const std::string_view a,
                                 const std::string_view b) {
    expect_true(a == b);
  };
  {
    ErrorBacktrace e;
    try {
      raise("invalid argument");
    } catch (...) {
      std::ignore = registerExceptionInErrorBacktrace(e);
    }
    expect_eq(e.getRawErrorMessage(), "invalid argument");
  }  // end of ConstructTest
  {
    ErrorBacktrace e;
    expect_false(::mgis::internal::f1(e));
    expect_eq(e.getRawErrorMessage(), "invalid call to f2\n* invalid call");
  }  // end of ConstructTest
  {
    ErrorBacktrace e;
    expect_false(isValid(::mgis::internal::f4(e)));
    expect_eq(e.getRawErrorMessage(),
              "using explicit return type, because of std::optional permissive "
              "constructor would not allow to use InvalidResult");
  }  // end of ConstructTest
  {
    ErrorBacktrace e;
    std::ignore = e.registerErrorMessage(
        "first error message\nwith details on multiple lines");
    std::ignore = e.registerErrorMessage("parent error message");
    expect_eq(e.getRawErrorMessage(),
              "parent error message\n"
              "* first error message\n"
              "* with details on multiple lines");
  }    // end of ConstructTest
#endif /* MGIS_USE_EXCEPTIONS_FOR_ERROR_REPORTING */
  return EXIT_SUCCESS;
}
