/*!
 * \file   UniformEvaluator.cxx
 * \brief
 * \author Thomas Helfer
 * \date   06/10/2025
 * \copyright Copyright (C) 2018-present CEA.
 * Use, modification and distribution are subject
 * to one of the following licences:
 * - GNU Lesser General Public License (LGPL), Version 3.0. (See accompanying
 *   file LICENCE-GNU-LGPL)
 * - CECILL-C,  Version 1.0 (See accompanying files
 *   CeCILL-C_V1-en.txt and CeCILL-C_V1-fr.txt).
 */

#include "MGIS/Function/BasicLinearSpace.hxx"
#include "MGIS/Function/UniformEvaluator.hxx"

namespace mgis::function {

  static_assert(EvaluatorConcept<UniformEvaluator<BasicLinearSpace, 1>>);
  static_assert(EvaluatorConcept<UniformEvaluator<BasicLinearSpace, 6>>);

}  // end of namespace mgis::function
