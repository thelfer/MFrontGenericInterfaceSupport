/*!
 * \file   include/MGIS/Behaviour/RotationMatrix.ixx
 * \brief
 * \author Thomas Helfer
 * \date   03/03/2021
 * \copyright Copyright (C) 2018-present CEA.
 * Use, modification and distribution are subject
 * to one of the following licences:
 * - GNU Lesser General Public License (LGPL), Version 3.0. (See accompanying
 *   file LICENCE-GNU-LGPL)
 * - CECILL-C,  Version 1.0 (See accompanying files
 *   CeCILL-C_V1-en.txt and CeCILL-C_V1-fr.txt).
 */

#ifndef LIB_MGIS_BEHAVIOUR_ROTATIONMATRIX_IXX
#define LIB_MGIS_BEHAVIOUR_ROTATIONMATRIX_IXX

namespace mgis::behaviour {

  inline std::array<mgis::real, 9u> buildRotationMatrix(
      const std::span<const mgis::real, 2u>& a) {
    return {a[0], -a[1], 0,  //
            a[1], a[0],  0,  //
            0,    0,     1};
  }  // end of buildRotationMatrix

  inline std::array<mgis::real, 9u> buildRotationMatrix(
      const std::span<const mgis::real, 3u>& a1,
      const std::span<const mgis::real, 3u>& a2) {
    return {a1[0], a2[0], a1[1] * a2[2] - a1[2] * a2[1],  //
            a1[1], a2[1], a1[2] * a2[0] - a1[0] * a2[2],  //
            a1[2], a2[2], a1[0] * a2[1] - a1[1] * a2[0]};
  }  // end of buildRotationMatrix

}  // end of namespace mgis::behaviour

#endif /* LIB_MGIS_BEHAVIOUR_ROTATIONMATRIX_IXX */
