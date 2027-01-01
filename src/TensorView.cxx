/*!
 * \file   TensorView.cxx
 * \brief
 * \author Thomas Helfer
 * \date   01/09/2025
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
#include "MGIS/Function/TFEL/Tensors.hxx"
#include "MGIS/Function/TFEL/TensorView.hxx"

namespace mgis::function {

  static_assert(
      EvaluatorConcept<TensorView<Function<BasicLinearSpace>,
                                  tfel::math::stensor<3u, mgis::real>>>);
  static_assert(
      FunctionConcept<TensorView<Function<BasicLinearSpace>,
                                 tfel::math::stensor<3u, mgis::real>>>);

  static_assert(
      number_of_components<TensorView<Function<BasicLinearSpace>,
                                      tfel::math::stensor<3u, mgis::real>>> ==
      6);

  static_assert(
      FunctionConcept<TensorView<Function<BasicLinearSpace>,
                                 tfel::math::stensor<3u, mgis::real>>>);

}  // end of namespace mgis::function
