/*!
 * \file   BasicLinearQuadratureSpace.cxx
 * \brief
 * \author Thomas Helfer
 * \date   02/05/2025
 * \copyright Copyright (C) 2018-present CEA.
 * Use, modification and distribution are subject
 * to one of the following licences:
 * - GNU Lesser General Public License (LGPL), Version 3.0. (See accompanying
 *   file LICENCE-GNU-LGPL)
 * - CECILL-C,  Version 1.0 (See accompanying files
 *   CeCILL-C_V1-en.txt and CeCILL-C_V1-fr.txt).
 */

#include "MGIS/Function/SpaceConcept.hxx"
#include "MGIS/Function/BasicLinearQuadratureSpace.hxx"

namespace mgis::function {

  static_assert(ElementSpaceConcept<BasicLinearQuadratureSpace<4>>);
  static_assert(LinearElementSpaceConcept<BasicLinearQuadratureSpace<4>>);
  static_assert(QuadratureSpaceConcept<BasicLinearQuadratureSpace<4>>);
  static_assert(LinearQuadratureSpaceConcept<BasicLinearQuadratureSpace<4>>);

}  // end of namespace mgis::function
