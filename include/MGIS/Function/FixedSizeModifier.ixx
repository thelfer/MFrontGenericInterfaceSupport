/*!
 * \file   MGIS/Function/FixedSizeModifier.ixx
 * \brief File which contains the implementation of the `FixedSizeModifier`
 * class declared in `MGIS/Function/FixedSizeModifier.hxx`.
 * \author Thomas Helfer
 * \date   07/05/2025
 * \copyright Copyright (C) 2018-present CEA.
 * Use, modification and distribution are subject
 * to one of the following licences:
 * - GNU Lesser General Public License (LGPL), Version 3.0. (See accompanying
 *   file LICENCE-GNU-LGPL)
 * - CECILL-C,  Version 1.0 (See accompanying files
 *   CeCILL-C_V1-en.txt and CeCILL-C_V1-fr.txt).
 */

#ifndef LIB_MGIS_FUNCTION_FIXEDSIZEMODIFIER_IXX
#define LIB_MGIS_FUNCTION_FIXEDSIZEMODIFIER_IXX

#include <array>
#include "MGIS/Raise.hxx"
#include "MGIS/Function/DataViewConcept.hxx"

namespace mgis::function {

  // the number of components of the underlying evaluator must be exactly `N`;
  // otherwise the message "invalid number of components" is registered in the
  // error handler
  template <EvaluatorConcept EvaluatorType, size_type N>
  requires(N > 0)  //
      constexpr bool FixedSizeModifier<EvaluatorType, N>::checkPreconditions(
          AbstractErrorHandler& eh, const EvaluatorType& values) {
    if (internals::disambiguateGetNumberOfComponents(values) != N) {
      return eh.registerErrorMessage("invalid number of components");
    }
    return true;
  }  // end of checkPreconditions

  template <EvaluatorConcept EvaluatorType, size_type N>
  requires(N > 0)  //
      constexpr FixedSizeModifier<EvaluatorType, N>::FixedSizeModifier(
          const EvaluatorType& e)
      : FixedSizeModifier(preconditions_check, e) {
  }  // end of FixedSizeModifier

  template <EvaluatorConcept EvaluatorType, size_type N>
  requires(N > 0)  //
      template <bool doPreconditionsCheck>
      constexpr FixedSizeModifier<EvaluatorType, N>::FixedSizeModifier(
          const PreconditionsCheck<doPreconditionsCheck>& pcheck,
          const EvaluatorType& e)
      : PreconditionsChecker<FixedSizeModifier>(pcheck, e),
        evaluator(e) {}  // end of FixedSizeModifier

  template <EvaluatorConcept EvaluatorType, size_type N>
  requires(N > 0)  //
      constexpr bool FixedSizeModifier<EvaluatorType, N>::check(
          AbstractErrorHandler& ctx) const {
    if (!internals::disambiguateCheck(ctx, this->evaluator)) {
      return false;
    }
    return checkPreconditions(ctx, this->evaluator);
  }

  template <EvaluatorConcept EvaluatorType, size_type N>
  requires(N > 0)  //
      constexpr decltype(auto)
      FixedSizeModifier<EvaluatorType, N>::getSpace() const {
    return internals::disambiguateGetSpace(this->evaluator);
  }

  template <EvaluatorConcept EvaluatorType, size_type N>
  requires(N > 0)  //
      constexpr size_type
      FixedSizeModifier<EvaluatorType, N>::getNumberOfComponents() const {
    return N;
  }

  // the call operators use the `data` method of the underlying evaluator when
  // it is available and apply the `getDataPointer` function to the result of
  // the call otherwise. A scalar is returned if `N` is equal to 1. If the
  // result type is a data view, a fixed size span viewing the values computed
  // by the evaluator is returned, otherwise the values are copied into a
  // `std::array`
  template <EvaluatorConcept EvaluatorType, size_type N>
  requires(N > 0)  //
      constexpr auto FixedSizeModifier<EvaluatorType, N>::operator()(
          const element_index<Space>& i) const
      requires((internals::EvaluatorResultQuery<EvaluatorType>::b1) &&
               (isEvaluatorResultTypeMappable<EvaluatorType>)) {
    constexpr auto has_data_method =
        requires(const EvaluatorType& rf, const element_index<Space>& ri) {
      { rf.data(unsafe, ri) } -> std::same_as<const real*>;
    };
    if constexpr (N == 1) {
      if constexpr (has_data_method) {
        return *(this->evaluator.data(unsafe, i));
      } else {
        return *(getDataPointer(this->evaluator(i)));
      }
    } else {
      if constexpr (has_data_method) {
        return std::span<const real, N>(this->evaluator.data(unsafe, i), N);
      } else {
        if constexpr (DataViewConcept<evaluator_result<EvaluatorType>>) {
          return std::span<const real, N>(getDataPointer(this->evaluator(i)),
                                          N);
        } else {
          auto r = std::array<real, N>{};
          const auto values = this->evaluator(i);
          for (size_type k = 0; k != N; ++k) {
            r[k] = getDataPointer(values)[k];
          }
          return r;
        }
      }
    }
  }  // end of operator()

  template <EvaluatorConcept EvaluatorType, size_type N>
  requires(N > 0)  //
      constexpr auto FixedSizeModifier<EvaluatorType, N>::operator()(
          const element_workspace<Space>& wk,
          const element_index<Space>& i) const
      requires((internals::EvaluatorResultQuery<EvaluatorType>::b2) &&
               (isEvaluatorResultTypeMappable<EvaluatorType>)) {
    constexpr auto has_data_method =
        requires(const EvaluatorType& rf, const element_workspace<Space>& rwk,
                 const element_index<Space>& ri) {
      { rf.data(unsafe, rwk, ri) } -> std::same_as<const real*>;
    };
    if constexpr (N == 1) {
      if constexpr (has_data_method) {
        return *(this->evaluator.data(unsafe, wk, i));
      } else {
        return *(getDataPointer(this->evaluator(wk, i)));
      }
    } else {
      if constexpr (has_data_method) {
        return std::span<const real, N>(this->evaluator.data(unsafe, wk, i), N);
      } else {
        if constexpr (DataViewConcept<evaluator_result<EvaluatorType>>) {
          return std::span<const real, N>(
              getDataPointer(this->evaluator(wk, i)), N);
        } else {
          auto r = std::array<real, N>{};
          const auto values = this->evaluator(wk, i);
          for (size_type k = 0; k != N; ++k) {
            r[k] = getDataPointer(values)[k];
          }
          return r;
        }
      }
    }
  }  // end of operator()

  template <EvaluatorConcept EvaluatorType, size_type N>
  requires(N > 0)  //
      constexpr auto FixedSizeModifier<EvaluatorType, N>::operator()(
          const cell_index<Space>& e,
          const quadrature_point_index<Space>& i) const
      requires((internals::EvaluatorResultQuery<EvaluatorType>::b3) &&
               (isEvaluatorResultTypeMappable<EvaluatorType>)) {
    constexpr auto has_data_method =
        requires(const EvaluatorType& rf, const cell_index<Space>& re,
                 const quadrature_point_index<Space>& ri) {
      { rf.data(unsafe, re, ri) } -> std::same_as<const real*>;
    };
    if constexpr (N == 1) {
      if constexpr (has_data_method) {
        return *(this->evaluator.data(unsafe, e, i));
      } else {
        return *(getDataPointer(this->evaluator(e, i)));
      }
    } else {
      if constexpr (has_data_method) {
        return std::span<const real, N>(this->evaluator.data(unsafe, e, i), N);
      } else {
        if constexpr (DataViewConcept<evaluator_result<EvaluatorType>>) {
          return std::span<const real, N>(getDataPointer(this->evaluator(e, i)),
                                          N);
        } else {
          auto r = std::array<real, N>{};
          const auto values = this->evaluator(e, i);
          for (size_type k = 0; k != N; ++k) {
            r[k] = getDataPointer(values)[k];
          }
          return r;
        }
      }
    }
  }  // end of operator()

  template <EvaluatorConcept EvaluatorType, size_type N>
  requires(N > 0)  //
      constexpr auto FixedSizeModifier<EvaluatorType, N>::operator()(
          const cell_workspace<Space>& wk,
          const cell_index<Space>& e,
          const quadrature_point_index<Space>& i) const
      requires((internals::EvaluatorResultQuery<EvaluatorType>::b4) &&
               (isEvaluatorResultTypeMappable<EvaluatorType>)) {
    constexpr auto has_data_method = requires(
        const EvaluatorType& rf, const cell_workspace<Space>& rwk,
        const cell_index<Space>& re, const quadrature_point_index<Space>& ri) {
      { rf.data(unsafe, rwk, re, ri) } -> std::same_as<const real*>;
    };
    if constexpr (N == 1) {
      if constexpr (has_data_method) {
        return *(this->evaluator.data(unsafe, wk, e, i));
      } else {
        return *(getDataPointer(this->evaluator(wk, e, i)));
      }
    } else {
      if constexpr (has_data_method) {
        return std::span<const real, N>(this->evaluator.data(unsafe, wk, e, i),
                                        N);
      } else {
        if constexpr (DataViewConcept<evaluator_result<EvaluatorType>>) {
          return std::span<const real, N>(
              getDataPointer(this->evaluator(wk, e, i)), N);
        } else {
          auto r = std::array<real, N>{};
          const auto values = this->evaluator(wk, e, i);
          for (size_type k = 0; k != N; ++k) {
            r[k] = getDataPointer(values)[k];
          }
          return r;
        }
      }
    }
  }

  template <size_type N, typename EvaluatorType>
  constexpr auto view(const EvaluatorType& f) requires(
      (N > 0) && (N != dynamic_extent) &&  //
      (EvaluatorConcept<std::decay_t<EvaluatorType>>)) {
    return FixedSizeModifier<std::decay_t<EvaluatorType>, N>(f);
  }  // end of view

  template <EvaluatorConcept EvaluatorType, size_type N>
  constexpr decltype(auto) getSpace(
      const FixedSizeModifier<EvaluatorType, N>& e) {
    return e.getSpace();
  }  // end of getSpace

  template <EvaluatorConcept EvaluatorType, size_type N>
  constexpr bool check(AbstractErrorHandler& eh,
                       const FixedSizeModifier<EvaluatorType, N>& e) {
    return e.check(eh);
  }  // end of check

  template <EvaluatorConcept EvaluatorType, size_type N>
  constexpr size_type getNumberOfComponents(
      const FixedSizeModifier<EvaluatorType, N>& e) {
    return e.getNumberOfComponents();
  }  // end of getNumberOfComponents

}  // end of namespace mgis::function

#endif /* LIB_MGIS_FUNCTION_FIXEDSIZEMODIFIER!_IXX */
