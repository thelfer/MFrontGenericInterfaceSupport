/*!
 * \file   MGIS/Function/TFEL/TensorModifier.ixx
 * \brief  File which contains the implementation of the `TensorModifier` class
 * declared in `MGIS/Function/TFEL/TensorModifier.hxx`.
 * \author Thomas Helfer
 * \date   13/05/2025
 * \copyright Copyright (C) 2018-present CEA.
 * Use, modification and distribution are subject
 * to one of the following licences:
 * - GNU Lesser General Public License (LGPL), Version 3.0. (See accompanying
 *   file LICENCE-GNU-LGPL)
 * - CECILL-C,  Version 1.0 (See accompanying files
 *   CeCILL-C_V1-en.txt and CeCILL-C_V1-fr.txt).
 */

#ifndef LIB_MGIS_FUNCTION_TFEL_TENSORMODIFIER_IXX
#define LIB_MGIS_FUNCTION_TFEL_TENSORMODIFIER_IXX

namespace mgis::function {

  template <TensorConcept TensorType, EvaluatorConcept EvaluatorType>
  requires(areTensorModifierRequirementsSatisfied<TensorType,
                                                  EvaluatorType>)  //
      constexpr size_type
      TensorModifier<TensorType,
                     EvaluatorType>::getNumberOfComponents() const MGIS_NOEXCEPT {
    return compile_time_size<TensorType>;
  }

  // the check of the modifier is the check of the underlying evaluator
  // followed by the check of the compatibility of its number of components
  // with the number of components of the tensorial type
  template <TensorConcept TensorType, EvaluatorConcept EvaluatorType>
  requires(areTensorModifierRequirementsSatisfied<TensorType,
                                                  EvaluatorType>)  //
      constexpr bool TensorModifier<TensorType, EvaluatorType>::check(
          AbstractErrorHandler& eh) const {
    const auto c =
        EvaluatorModifierBase<TensorModifier<TensorType, EvaluatorType>,
                              EvaluatorType>::check(eh);
    if (!c) {
      return false;
    }
    const auto nc =
        internals::disambiguateGetNumberOfComponents(this->evaluator);
    if (nc != compile_time_size<TensorType>) {
      return eh.registerErrorMessage("invalid number of components");
    }
    return true;
  }

  // the values returned by the underlying evaluator are mapped to a read-only
  // tensor if they are stored in memory owned by another object (that is if
  // they match the `DataViewConcept` concept), a tensor owning a copy of these
  // values is returned otherwise
  template <TensorConcept TensorType, EvaluatorConcept EvaluatorType>
  requires(areTensorModifierRequirementsSatisfied<TensorType,
                                                  EvaluatorType>)  //
      constexpr auto TensorModifier<TensorType, EvaluatorType>::apply(
          const evaluator_result<EvaluatorType>& values) const {
    if constexpr (DataViewConcept<evaluator_result<EvaluatorType>>) {
      return tfel::math::map<const TensorType>(getDataPointer(values));
    } else {
      return TensorType(
          tfel::math::map<const TensorType>(getDataPointer(values)));
    }
  }  // end of apply

  template <TensorConcept TensorType, EvaluatorConcept EvaluatorType>
  constexpr bool check(AbstractErrorHandler& eh,
                       const TensorModifier<TensorType, EvaluatorType>& e) {
    return e.check(eh);
  }  // end of check

  template <TensorConcept TensorType, EvaluatorConcept EvaluatorType>
  constexpr mgis::size_type getNumberOfComponents(
      const TensorModifier<TensorType, EvaluatorType>& e) MGIS_NOEXCEPT {
    return e.getNumberOfComponents();
  }

}  // end of namespace mgis::function

#endif /* LIB_MGIS_FUNCTION_TFEL_TENSORMODIFIER_IXX */
