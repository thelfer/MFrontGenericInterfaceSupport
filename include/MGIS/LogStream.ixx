/*!
 * \file   MGIS/LogStream.ixx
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

#ifndef LIB_MGIS_LOGSTREAM_IXX
#define LIB_MGIS_LOGSTREAM_IXX

namespace mgis {

  template <typename... Args>
  void warning(std::ostream &os, Args &&...args) MGIS_NOEXCEPT {
    os << "[warning]: ";
    (os << ... << std::forward<Args>(args));
    os << std::endl;
  }  // end of namespace mgis

  template <typename... Args>
  void debug(std::ostream &os, Args &&...args) MGIS_NOEXCEPT {
    os << "[debug]: ";
    (os << ... << std::forward<Args>(args));
    os << std::endl;
  }  // end of namespace mgis

}  // end of namespace mgis

#endif /* LIB_MGIS_LOGSTREAM_IXX */
