/*!
 * \file   MGIS/AbstractErrorHandler.hxx
 * \brief
 * \author Thomas Helfer
 * \date   04/06/2025
 * \copyright Copyright (C) 2018-present CEA.
 * Use, modification and distribution are subject
 * to one of the following licences:
 * - GNU Lesser General Public License (LGPL), Version 3.0. (See accompanying
 *   file LICENCE-GNU-LGPL)
 * - CECILL-C,  Version 1.0 (See accompanying files
 *   CeCILL-C_V1-en.txt and CeCILL-C_V1-fr.txt).
 */

#ifndef LIB_MGIS_ABSTRACTERRORHANDLER_HXX
#define LIB_MGIS_ABSTRACTERRORHANDLER_HXX

#include "MGIS/Config.hxx"
#include "MGIS/InvalidResult.hxx"
#include "MGIS/Utilities/OptionalReference.hxx"

// source_location  seems badly supported by the current compilers (2022):
// - with some compilers, this header is missing
// - with clang this header exists, but std::source_location is undefined
// The following tests tries to handle all those corner cases. In the
// future, this shall be removed...
#ifdef MGIS_DEBUG
#if __has_include(<source_location>)
#ifndef __clang__
#include <source_location>
#include <cstdint>
#define MGIS_USE_SOURCE_LOCATION_INFORMATION
#endif /* __clang */
#else
#endif /* __has_include(<source_location>) */
#endif /* MGIS_DEBUG */

namespace mgis {

  /*!
   * \brief base class for error handlers
   * This class shall be used as arguments to
   * `checkPreconditions` methods
   */
  struct MGIS_EXPORT AbstractErrorHandler {
#ifdef MGIS_USE_SOURCE_LOCATION_INFORMATION
    /*!
     * \brief register a new error message
     * \param[in] e: error message
     * \param[in] l: description of the call site
     * \note for convenience, this method always return an invalid object
     */
    virtual InvalidResult registerErrorMessage(
        const char *const,
        const std::source_location & = std::source_location::current()) = 0;
#else
    /*!
     * \brief register a new error message
     * \param[in] e: error message
     * \note for convenience, this method always return an invalid object
     */
    virtual InvalidResult registerErrorMessage(const char *const) = 0;
#endif
    //! \brief destructor
    virtual constexpr ~AbstractErrorHandler() = default;
  };

}  // end of namespace mgis

#endif /* LIB_MGIS_ABSTRACTERRORHANDLER_HXX */
