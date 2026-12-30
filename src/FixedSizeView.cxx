/*!
 * \file   FixedSizeView.cxx
 * \brief
 * \author Thomas Helfer
 * \date   02/10/2025
 * \copyright Copyright (C) 2018-present CEA.
 * Use, modification and distribution are subject
 * to one of the following licences:
 * - GNU Lesser General Public License (LGPL), Version 3.0. (See accompanying
 *   file LICENCE-GNU-LGPL)
 * - CECILL-C,  Version 1.0 (See accompanying files
 *   CeCILL-C_V1-en.txt and CeCILL-C_V1-fr.txt).
 */

#include "MGIS/Function/BasicLinearSpace.hxx"
#include "MGIS/Function/Function.hxx"
#include "MGIS/Function/FixedSizeView.hxx"

namespace mgis::function {

  static_assert(FunctionConcept<FixedSizeView<Function<BasicLinearSpace>, 1>>);

}  // end of namespace mgis::function
