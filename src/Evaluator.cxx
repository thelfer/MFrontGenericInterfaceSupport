/*!
 * \file   Evaluators.cxx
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

#include "MGIS/Function/BasicLinearSpace.hxx"
#include "MGIS/Function/Evaluator.hxx"
#include "MGIS/Function/FixedSizeModifier.hxx"

namespace mgis::function {

  static_assert(
      std::same_as<decltype(getSpace(std::declval<FixedSizeModifier<
                                         FunctionEvaluator<BasicLinearSpace>,
                                         9>>())
                                .size()),
                   size_type>);
  static_assert(
      std::same_as<SpaceTraits<BasicLinearSpace>::size_type, size_type>);

  static_assert(std::same_as<
                evaluator_result<
                    FixedSizeModifier<FunctionEvaluator<BasicLinearSpace>, 9>>,
                std::span<const real, 9>>);
  static_assert(internals::CompileTimeSize<real>::value == 1);
  static_assert(internals::CompileTimeSize<std::span<real, 9>>::value == 9);
  static_assert(internals::CompileTimeSize<std::span<const real, 9>>::value ==
                9);
  static_assert(compile_time_size<std::span<const real>> == dynamic_extent);

  static_assert(
      number_of_components<
          FixedSizeModifier<FunctionEvaluator<BasicLinearSpace>, 9>> == 9);
  static_assert(internals::checkEvaluatorNumberOfComponentsCompatibility<
                FunctionView<BasicLinearSpace>&,
                6>());
  static_assert(internals::checkEvaluatorNumberOfComponentsCompatibility<
                FixedSizeModifier<FunctionEvaluator<BasicLinearSpace>, 9>,
                9>());

  static_assert(EvaluatorConcept<
                FixedSizeModifier<FunctionEvaluator<BasicLinearSpace>, 9>>);
  static_assert(!FunctionConcept<
                FixedSizeModifier<FunctionEvaluator<BasicLinearSpace>, 9>>);

}  // end of namespace mgis::function
