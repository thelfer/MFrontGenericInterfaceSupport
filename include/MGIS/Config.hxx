/*!
 * \file   include/MGIS/Config.hxx
 * \brief
 * \author Thomas Helfer
 * \date   19/06/2018
 * \copyright Copyright (C) 2018-present CEA.
 * Use, modification and distribution are subject
 * to one of the following licences:
 * - GNU Lesser General Public License (LGPL), Version 3.0. (See accompanying
 *   file LICENCE-GNU-LGPL)
 * - CECILL-C,  Version 1.0 (See accompanying files
 *   CeCILL-C_V1-en.txt and CeCILL-C_V1-fr.txt).
 */

#ifndef LIB_MGIS_CONFIG_HXX
#define LIB_MGIS_CONFIG_HXX

#include <limits>
#include <string_view>
#include "MGIS/Config-c.h"

/*!
 * \def MGIS_NOEXCEPT
 * \brief exception specification of the functions which may report an error.
 *
 * If MGIS_USE_EXCEPTIONS_FOR_ERROR_REPORTING is defined, reporting an error
 * throws an exception, which must not reach a `noexcept` function: this would
 * terminate the process. This macro is thus empty in this case and is equal to
 * `noexcept` otherwise.
 */
#ifdef MGIS_USE_EXCEPTIONS_FOR_ERROR_REPORTING
#define MGIS_NOEXCEPT
#else /* MGIS_USE_EXCEPTIONS_FOR_ERROR_REPORTING */
#define MGIS_NOEXCEPT noexcept
#endif /* MGIS_USE_EXCEPTIONS_FOR_ERROR_REPORTING */

namespace mgis::config {

  /*!
   * \brief policy used in case of contract violation
   */
  enum struct ContractViolationPolicy { ABORT, RAISE };

  /*!
   * \brief variable stating which policy is used for
   * reporting a contract violation
   *
   * By default, `std::abort` is called.
   *
   * If `MGIS_USE_EXCEPTIONS_FOR_CONTRACT_VIOLATION` is defined
   * `mgis::raise` is called.
   */
  inline constexpr auto contract_violation_policy =
#ifdef MGIS_USE_EXCEPTIONS_FOR_CONTRACT_VIOLATION
      ContractViolationPolicy::RAISE;
#else
      ContractViolationPolicy::ABORT;
#endif

  /*!
   * \brief  error reporting policy used by default when a Context is
   * available.
   */
  enum struct ErrorReportPolicy { INVALIDRESULT, RAISE, ABORT };

  /*!
   * \brief variable stating which policy is used by default  for
   * reporting a runtime error when using a context.
   *
   * By default, error are reported by returning an invalid result and
   * registring an error message in a context
   *
   * If MGIS_USE_EXCEPTIONS_FOR_ERROR_REPORTING is defined, registring
   * an error message in a context, `mgis::raise` is called
   *
   * If MGIS_USE_ABORT_FOR_ERROR_REPORTING is defined, registring
   * an error message in a context, the error message is printed
   * an the standard error stream and `std::abort` is called.
   *
   * \note if `setErrorReportingAsFatal` is called, this policy
   * is ignored as any error will lead to display the error message
   * on the standard error stream and call `std::abort`.
   */
  inline constexpr auto default_error_report_policy =
#ifdef MGIS_USE_EXCEPTIONS_FOR_ERROR_REPORTING
#ifdef MGIS_USE_ABORT_FOR_ERROR_REPORTING
#error \
    "MGIS_USE_EXCEPTIONS_FOR_ERROR_REPORTING and " \
        "MGIS_USE_ABORT_FOR_ERROR_REPORTING " \
        "are mutually exclusive"
#endif /* MGIS_USE_ABORT_FOR_ERROR_REPORTING */
      ErrorReportPolicy::RAISE;
#else /* MGIS_USE_EXCEPTIONS_FOR_ERROR_REPORTING */
#ifdef MGIS_USE_ABORT_FOR_ERROR_REPORTING
      ErrorReportPolicy::ABORT;
#else
      ErrorReportPolicy::INVALIDRESULT;
#endif
#endif /* MGIS_USE_EXCEPTIONS_FOR_ERROR_REPORTING */

}  // end of namespace mgis::config

namespace mgis::attributes {

  /*!
   * \brief an attribute use to indicate that a method or a function as being
   * unsafe without precautions
   */
  struct UnsafeAttribute {};
  /*!
   * \brief an attribute use to indicate that a method may throw or not
   */
  template <bool>
  struct ThrowingAttribute {};

  /*!
   * \brief an attribute use to indicate that a method may abort the process in
   * case of error is the boolean value is true
   */
  template <bool>
  struct AbortingAttribute {};

}  // namespace mgis::attributes

namespace mgis {

  //
  inline constexpr auto unsafe = attributes::UnsafeAttribute{};
  //
  inline constexpr auto throwing = attributes::ThrowingAttribute<true>{};
  //
  inline constexpr auto not_throwing = attributes::ThrowingAttribute<false>{};
  //
  inline constexpr auto aborting = attributes::AbortingAttribute<true>{};

  //! \brief a simple alias to the the default indexing type used by mgis
  using size_type = mgis_size_type;

  //! \brief alias to the numeric type used
  using real = mgis_real;

  //! \brief a constant whose role is similar to std::dynamic_extent
  inline constexpr size_type dynamic_extent =
      std::numeric_limits<size_type>::max();

  //! brief a simple alias
  using TerminateHandler = void (*)(std::string_view);
  /*!
   * \brief specify a new terminate handler
   * \param[in] h: handler
   */
  MGIS_EXPORT void setTerminateHandler(const TerminateHandler) MGIS_NOEXCEPT;
  /*!
   * \brief call the terminate handler
   * \param[in] msg: message
   */
  MGIS_NORETURN MGIS_EXPORT void terminate(std::string_view);
  /*!
   * \brief call the terminate handler
   * \param[in] msg: message
   *
   * \note this function is simply an alias to `terminate`
   */
  MGIS_NORETURN MGIS_EXPORT void abort(std::string_view);

}  // end of namespace mgis

#endif /* LIB_MGIS_CONFIG_HXX */
