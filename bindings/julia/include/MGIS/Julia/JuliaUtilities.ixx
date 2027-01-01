/*!
 * \file   JuliaUtilities.ixx
 * \brief
 * \author th202608
 * \date   16/05/2019
 * \copyright Copyright (C) 2018-present CEA.
 * Use, modification and distribution are subject
 * to one of the following licences:
 * - GNU Lesser General Public License (LGPL), Version 3.0. (See accompanying
 *   file LICENCE-GNU-LGPL)
 * - CECILL-C,  Version 1.0 (See accompanying files
 *   CeCILL-C_V1-en.txt and CeCILL-C_V1-fr.txt).
 */

#ifndef LIB_MGIS_JULIA_JULIAUTILITIES_IXX
#define LIB_MGIS_JULIA_JULIAUTILITIES_IXX

#include <cstdint>
#include <algorithm>

namespace mgis {

  namespace julia {

    template <typename T>
    jlcxx::ConstArray<T, 1u> make_view(const std::vector<T>& v) {
      return jlcxx::make_const_array(v.data(), v.size());
    }  // end of make_view

    template <typename T>
    void assign(std::vector<T>& d, const jlcxx::ArrayRef<T>& s) {
      if (d.size() != s.size()) {
        mgis::raise<std::range_error>(
            "assign: both objects have unmatched size");
      }
      for (decltype(d.size()) i = 0; i != d.size(); ++i) {
        d[i] = s[i];
      }
    }  // end of assign

  }  // end of namespace julia

}  // end of namespace mgis

#endif /* LIB_MGIS_JULIA_JULIAUTILITIES_IXX */
