/*!
 * \file   include/MGIS/Behaviour/Integrate.ixx
 * \brief
 * \author Thomas Helfer
 * \date   01/08/2018
 * \copyright Copyright (C) 2018-present CEA.
 * Use, modification and distribution are subject
 * to one of the following licences:
 * - GNU Lesser General Public License (LGPL), Version 3.0. (See accompanying
 *   file LICENCE-GNU-LGPL)
 * - CECILL-C,  Version 1.0 (See accompanying files
 *   CeCILL-C_V1-en.txt and CeCILL-C_V1-fr.txt).
 */

#ifndef LIB_MGIS_BEHAVIOUR_INTEGRATE_IXX
#define LIB_MGIS_BEHAVIOUR_INTEGRATE_IXX

#include <algorithm>
#include "MGIS/Behaviour/Behaviour.hxx"

namespace mgis::behaviour {

  inline int integrate(BehaviourDataView& d, const Behaviour& b) {
    std::copy(b.options.begin(), b.options.end(), d.K + 1);
    return b.b(&d);
  }  // end of integrate

}  // end of namespace mgis::behaviour

#endif /* LIB_MGIS_BEHAVIOUR_INTEGRATE_IXX */
