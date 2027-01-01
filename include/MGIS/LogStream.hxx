/*!
 * \file   LogStream.hxx
 * \brief
 * \author Thomas Helfer
 * \date   24/02/2026
 * \copyright Copyright (C) 2018-present CEA.
 * Use, modification and distribution are subject
 * to one of the following licences:
 * - GNU Lesser General Public License (LGPL), Version 3.0. (See accompanying
 *   file LICENCE-GNU-LGPL)
 * - CECILL-C,  Version 1.0 (See accompanying files
 *   CeCILL-C_V1-en.txt and CeCILL-C_V1-fr.txt).
 */

#ifndef LIB_MGIS_LOGSTREAM_HXX
#define LIB_MGIS_LOGSTREAM_HXX

#include <iosfwd>
#include <string>
#include <memory>
#include <utility>
#include <string_view>
#include "MGIS/Config.hxx"

namespace mgis {

  /*!
   * \return the default log stream
   *
   * \note by default, std::cout is returned
   */
  MGIS_EXPORT MGIS_NODISCARD std::ostream& getDefaultLogStream() MGIS_NOEXCEPT;
  /*!
   * \brief set the default log stream as a file.
   *
   * \return a pair whose firt term indicates if the operation was successful.
   * In case of failure, the second term contains if an error message.
   *
   * \param[in] n: file name
   * \note In parallel, each process shall have its own output file or call
   * `disableDefaultLogStream` except on the root process
   */
  MGIS_EXPORT MGIS_NODISCARD std::pair<bool, std::string> setDefaultLogStream(
      std::string_view) MGIS_NOEXCEPT;
  /*!
   * \brief set the default log stream from an exisiting output stream
   *
   * \param[in, out] os: output stream
   * \note the user is responsible for ensuring that the given object is alive
   */
  MGIS_EXPORT void setDefaultLogStream(std::ostream&) MGIS_NOEXCEPT;
  /*!
   * \brief set the default log stream from an exisiting output stream
   *
   * \param[in, out] os: output stream
   * \note if the given pointer is null, `resetDefaultLogStream` is called
   */
  MGIS_EXPORT void setDefaultLogStream(std::shared_ptr<std::ostream>)
      MGIS_NOEXCEPT;
  //! \brief reset the default log stream
  MGIS_EXPORT void resetDefaultLogStream() MGIS_NOEXCEPT;
  /*!
   *  \brief disable the default log stream
   *
   * \note logging is disable by creating a no-op output stream
   */
  MGIS_EXPORT void disableDefaultLogStream() MGIS_NOEXCEPT;
  /*!
   * \brief list of available colors for output stream
   * \note this only works on the terminal
   */
  enum struct OutputStreamColors {
    BLACK,
    RED,
    GREEN,
    YELLOW,
    BLUE,
    PURPLE,
    LIGHTBLUE,
    WHITE,
    RESET
  };
  /*!
   * \brief change the color of the output for warnings for red
   * \param[out] out: output stream
   * \param[in] c: color
   * \note this only works on the terminal
   */
  MGIS_EXPORT void setStreamColor(std::ostream&,
                                  const OutputStreamColors) MGIS_NOEXCEPT;
  /*!
   * \brief reset the color of the output
   * \param[out] out: output stream
   * \param[in] l: verbosity level
   */
  MGIS_EXPORT void resetStreamColor(std::ostream&) MGIS_NOEXCEPT;
  /*!
   * \brief print a warning message
   *
   * \tparam Args: types of the arguments
   * \param[in] args: streamed object
   */
  template <typename... Args>
  void warning(std::ostream&, Args&&...) MGIS_NOEXCEPT;
  /*!
   * \brief print message for debugging
   *
   * \tparam Args: types of the arguments
   * \param[in] args: streamed object
   */
  template <typename... Args>
  void debug(std::ostream&, Args&&...) MGIS_NOEXCEPT;

  MGIS_EXPORT void setErrorColor(std::ostream&) MGIS_NOEXCEPT;
  MGIS_EXPORT void setWarningColor(std::ostream&) MGIS_NOEXCEPT;

}  // end of namespace mgis

#include "MGIS/LogStream.ixx"

#endif /* LIB_MGIS_LOGSTREAM_HXX */
