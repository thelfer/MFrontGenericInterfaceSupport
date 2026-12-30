/*!
 * \file   MGIS/Function/ScatteredMemoryAccessFunctionViewBase.ixx
 * \brief File which contains the implementation of the
 * `ScatteredMemoryAccessFunctionViewBase` class declared in
 * `MGIS/Function/ScatteredMemoryAccessFunctionViewBase.hxx`.
 * \author Thomas Helfer
 * \date   26/10/2025
 * \copyright Copyright (C) 2018-present CEA.
 * Use, modification and distribution are subject
 * to one of the following licences:
 * - GNU Lesser General Public License (LGPL), Version 3.0. (See accompanying
 *   file LICENCE-GNU-LGPL)
 * - CECILL-C,  Version 1.0 (See accompanying files
 *   CeCILL-C_V1-en.txt and CeCILL-C_V1-fr.txt).
 */

#ifndef LIB_MGIS_FUNCTION_SCATTEREDMEMORYACCESSFUNCTIONVIEWBASE_IXX
#define LIB_MGIS_FUNCTION_SCATTEREDMEMORYACCESSFUNCTIONVIEWBASE_IXX

namespace mgis::function {

  // the views of the components are built by expanding a pack of indices over
  // the components; the function returns an empty optional when the number of
  // values does not match the number of components multiplied by the size of
  // the space
  template <size_type N, typename Space>
  constexpr std::optional<
      std::array<FunctionView<Space,
                              FunctionDataLayoutDescription{.data_size = 1,
                                                            .data_stride = 1}>,
                 N>>
  splitArrayIntoScalarFunctionViews(AbstractErrorHandler& ctx,
                                    const Space& space,
                                    std::span<real> values) {
    using ScalarFunctionView =
        FunctionView<Space, FunctionDataLayoutDescription{.data_size = 1,
                                                          .data_stride = 1}>;
    const auto ne = getSpaceSize(space);
    if (values.size() != N * ne) {
      return ctx.registerErrorMessage("invalid number of values");
    }
    return
        [&space, &values, &ne ]<std::size_t... Is>(std::index_sequence<Is...>)
            ->std::array<ScalarFunctionView, N> {
      return {ScalarFunctionView(space, values.subspan(Is * ne, ne))...};
    }
    (std::make_index_sequence<N>());
  }  // end of splitArrayIntoScalarFunctionViews

  template <size_type N, typename Space>
  constexpr std::optional<
      std::array<FunctionView<Space,
                              FunctionDataLayoutDescription{.data_size = 1,
                                                            .data_stride = 1},
                              false>,
                 N>>
  splitArrayIntoScalarFunctionViews(AbstractErrorHandler& ctx,
                                    const Space& space,
                                    std::span<const real> values) {
    using ScalarFunctionView = FunctionView<
        Space, FunctionDataLayoutDescription{.data_size = 1, .data_stride = 1},
        false>;
    const auto ne = getSpaceSize(space);
    if (values.size() != N * ne) {
      return ctx.registerErrorMessage("invalid number of values");
    }
    return
        [&space, &values, &ne ]<std::size_t... Is>(std::index_sequence<Is...>)
            ->std::array<ScalarFunctionView, N> {
      return {ScalarFunctionView(space, values.subspan(Is * ne, ne))...};
    }
    (std::make_index_sequence<N>());
  }  // end of splitArrayIntoScalarFunctionViews

  // the result of `splitArrayIntoScalarFunctionViews` is dereferenced without
  // checking: the number of values is assumed to have been checked by the
  // `checkPreconditions` function before the split is performed
  template <FunctionalSpaceConcept Space, size_type N, bool is_mutable>
  requires(N > 0)  //
      constexpr auto ScatteredMemoryAccessFunctionViewBase<
          Space,
          N,
          is_mutable>::splitValues(const Space& space, std::span<real> values) {
    auto ctx = ContractViolationHandler{};
    return *(splitArrayIntoScalarFunctionViews<N>(ctx, space, values));
  }  // end of splitValues

  template <FunctionalSpaceConcept Space, size_type N, bool is_mutable>
  requires(N > 0)  //
      constexpr auto ScatteredMemoryAccessFunctionViewBase<
          Space,
          N,
          is_mutable>::splitValues(const Space& space,
                                   std::span<const real> values) {
    auto ctx = ContractViolationHandler{};
    return *(splitArrayIntoScalarFunctionViews<N>(ctx, space, values));
  }  // end of splitValues

  template <FunctionalSpaceConcept Space, size_type N, bool is_mutable>
  requires(N > 0)  //
      constexpr bool ScatteredMemoryAccessFunctionViewBase<Space,
                                                           N,
                                                           is_mutable>::
          checkPreconditions(
              AbstractErrorHandler& eh,
              const std::array<ScalarComponentFunctionView, N>& components) {
    for (size_type i = 1; i != N; ++i) {
      if (!areEquivalent(components[0].getSpace(), components[i].getSpace())) {
        return eh.registerErrorMessage("unmatched spaces");
      }
    }
    for (const auto& c : components) {
      if (!check(eh, c)) {
        return false;
      }
    }
    return true;
  }  // end of checkPreconditions

  template <FunctionalSpaceConcept Space, size_type N, bool is_mutable>
  requires(N > 0)  //
      constexpr ScatteredMemoryAccessFunctionViewBase<Space, N, is_mutable>::
          ScatteredMemoryAccessFunctionViewBase(
              const std::array<ScalarComponentFunctionView, N>& components)
      : ScatteredMemoryAccessFunctionViewBase(preconditions_check, components) {
  }  // end of ScatteredMemoryAccessFunctionViewBase

  template <FunctionalSpaceConcept Space, size_type N, bool is_mutable>
  requires(N > 0)  //
      template <bool doPreconditionsCheck>
      constexpr ScatteredMemoryAccessFunctionViewBase<Space, N, is_mutable>::
          ScatteredMemoryAccessFunctionViewBase(
              const PreconditionsCheck<doPreconditionsCheck>& pcheck,
              const std::array<ScalarComponentFunctionView, N>& components)
      : PreconditionsChecker<ScatteredMemoryAccessFunctionViewBase>(pcheck,
                                                                    components),
        function_components(components) {
  }  // end of ScatteredMemoryAccessFunctionViewBase

  template <FunctionalSpaceConcept Space, size_type N, bool is_mutable>
  requires(N > 0)  //
      constexpr bool ScatteredMemoryAccessFunctionViewBase<
          Space,
          N,
          is_mutable>::checkPreconditions(AbstractErrorHandler& eh,
                                          const Space& space,
                                          std::span<const real> values)  //
      requires(!is_mutable) {
    const auto ne = getSpaceSize(space);
    if (values.size() != N * ne) {
      return eh.registerErrorMessage("invalid number of values");
    }
    return true;
  }  // end of checkPreconditions

  template <FunctionalSpaceConcept Space, size_type N, bool is_mutable>
  requires(N > 0)  //
      constexpr ScatteredMemoryAccessFunctionViewBase<Space, N, is_mutable>::
          ScatteredMemoryAccessFunctionViewBase(
              const Space& space,
              std::span<const real> values) requires(!is_mutable)
      : ScatteredMemoryAccessFunctionViewBase(
            preconditions_check, space, values) {
  }  // end of ScatteredMemoryAccessFunctionViewBase

  template <FunctionalSpaceConcept Space, size_type N, bool is_mutable>
  requires(N > 0)  //
      template <bool doPreconditionsCheck>
      constexpr ScatteredMemoryAccessFunctionViewBase<Space, N, is_mutable>::
          ScatteredMemoryAccessFunctionViewBase(
              const PreconditionsCheck<doPreconditionsCheck>& pcheck,
              const Space& space,
              std::span<const real> values) requires(!is_mutable)
      : PreconditionsChecker<ScatteredMemoryAccessFunctionViewBase>(
            pcheck, space, values),
        function_components(splitValues(space, values)) {
  }  // end of ScatteredMemoryAccessFunctionViewBase

  template <FunctionalSpaceConcept Space, size_type N, bool is_mutable>
  requires(N > 0)  //
      constexpr bool ScatteredMemoryAccessFunctionViewBase<
          Space,
          N,
          is_mutable>::checkPreconditions(AbstractErrorHandler& eh,
                                          const Space& space,
                                          std::span<real> values) {
    const auto ne = getSpaceSize(space);
    if (values.size() != N * ne) {
      return eh.registerErrorMessage("invalid number of values");
    }
    return true;
  }  // end of checkPreconditions

  template <FunctionalSpaceConcept Space, size_type N, bool is_mutable>
  requires(N > 0)  //
      constexpr ScatteredMemoryAccessFunctionViewBase<Space, N, is_mutable>::
          ScatteredMemoryAccessFunctionViewBase(const Space& space,
                                                std::span<real> values)
      : ScatteredMemoryAccessFunctionViewBase(
            preconditions_check, space, values) {
  }  // end of ScatteredMemoryAccessFunctionViewBase

  template <FunctionalSpaceConcept Space, size_type N, bool is_mutable>
  requires(N > 0)  //
      template <bool doPreconditionsCheck>
      constexpr ScatteredMemoryAccessFunctionViewBase<Space, N, is_mutable>::
          ScatteredMemoryAccessFunctionViewBase(
              const PreconditionsCheck<doPreconditionsCheck>& pcheck,
              const Space& space,
              std::span<real> values)
      : PreconditionsChecker<ScatteredMemoryAccessFunctionViewBase>(
            pcheck, space, values),
        function_components(splitValues(space, [&values] {
          if constexpr (is_mutable) {
            return values;
          } else {
            return std::span<const real>{values};
          }
        }())) {
  }  // end of ScatteredMemoryAccessFunctionViewBase

  template <FunctionalSpaceConcept Space, size_type N, bool is_mutable>
  requires(N > 0)  //
      constexpr const Space& ScatteredMemoryAccessFunctionViewBase<
          Space,
          N,
          is_mutable>::getSpace() const MGIS_NOEXCEPT {
    return this->function_components[0].getSpace();
  }  // end of getSpace

  // the addresses of the values of all the components at a given integration
  // point are gathered by expanding a pack of indices over the components
  template <FunctionalSpaceConcept Space, size_type N, bool is_mutable>
  requires(N > 0)  //
      constexpr
      typename ScatteredMemoryAccessFunctionViewBase<Space, N, is_mutable>::
          template MutableValues<N>  //
      ScatteredMemoryAccessFunctionViewBase<Space, N, is_mutable>::
          getValuesPointers(const size_type i) requires(
              is_mutable&& LinearElementSpaceConcept<Space> &&
              (!hasElementWorkspace<Space>)) {
    return [ this, i ]<std::size_t... Is>(std::index_sequence<Is...>)
        ->std::array<real*, N> {
      return {&this->function_components[Is](i)...};
    }
    (std::make_index_sequence<N>());
  }  // end of getValuesPointers

  template <FunctionalSpaceConcept Space, size_type N, bool is_mutable>
  requires(N > 0)  //
      constexpr
      typename ScatteredMemoryAccessFunctionViewBase<Space, N, is_mutable>::
          template MutableValues<N>  //
      ScatteredMemoryAccessFunctionViewBase<Space, N, is_mutable>::
          getValuesPointers(const size_type e,
                            const size_type q)  //
      requires(is_mutable&& LinearQuadratureSpaceConcept<Space> &&
               (!hasCellWorkspace<Space>)) {
    return [ this, e, q ]<std::size_t... Is>(std::index_sequence<Is...>)
        ->std::array<real*, N> {
      return {&this->function_components[Is](e, q)...};
    }
    (std::make_index_sequence<N>());
  }  // end of getValuesPointers

  template <FunctionalSpaceConcept Space, size_type N, bool is_mutable>
  requires(N > 0)  //
      constexpr
      typename ScatteredMemoryAccessFunctionViewBase<Space, N, is_mutable>::
          template ConstValues<N>  //
      ScatteredMemoryAccessFunctionViewBase<
          Space,
          N,
          is_mutable>::getValuesPointers(const size_type i) const  //
      requires(LinearElementSpaceConcept<Space> &&
               (!hasElementWorkspace<Space>)) {
    return [ this, i ]<std::size_t... Is>(std::index_sequence<Is...>)
        ->std::array<const real*, N> {
      return {&this->function_components[Is](i)...};
    }
    (std::make_index_sequence<N>());
  }  // end of getValuesPointers

  template <FunctionalSpaceConcept Space, size_type N, bool is_mutable>
  requires(N > 0)  //
      constexpr
      typename ScatteredMemoryAccessFunctionViewBase<Space, N, is_mutable>::
          template ConstValues<N>  //
      ScatteredMemoryAccessFunctionViewBase<Space, N, is_mutable>::
          getValuesPointers(const size_type e, const size_type q) const  //
      requires(LinearQuadratureSpaceConcept<Space> &&
               (!hasCellWorkspace<Space>)) {
    return [ this, e, q ]<std::size_t... Is>(std::index_sequence<Is...>)
        ->std::array<const real*, N> {
      return {&this->function_components[Is](e, q)...};
    }
    (std::make_index_sequence<N>());
  }  // end of getValuesPointers

  template <FunctionalSpaceConcept Space, size_type N, bool is_mutable>
  requires(N > 0)  //
      template <size_type begin, size_type size>
      constexpr
      typename ScatteredMemoryAccessFunctionViewBase<Space, N, is_mutable>::
          template MutableValues<size>  //
      ScatteredMemoryAccessFunctionViewBase<Space, N, is_mutable>::
          getValuesPointers(const size_type i)  //
      requires((begin + size <= N) && is_mutable &&
               LinearElementSpaceConcept<Space> &&
               (!hasElementWorkspace<Space>)) {
    return [ this, i ]<std::size_t... Is>(std::index_sequence<Is...>)
        ->std::array<real*, size> {
      return {&this->function_components[begin + Is](i)...};
    }
    (std::make_index_sequence<size>());
  }  // end of getValuesPointers

  template <FunctionalSpaceConcept Space, size_type N, bool is_mutable>
  requires(N > 0)  //
      template <size_type begin, size_type size>
      constexpr
      typename ScatteredMemoryAccessFunctionViewBase<Space, N, is_mutable>::
          template MutableValues<size>  //
      ScatteredMemoryAccessFunctionViewBase<Space, N, is_mutable>::
          getValuesPointers(const size_type e,
                            const size_type q)  //
      requires((begin + size <= N) && is_mutable &&
               LinearQuadratureSpaceConcept<Space> &&
               (!hasCellWorkspace<Space>)) {
    return [ this, e, q ]<std::size_t... Is>(std::index_sequence<Is...>)
        ->std::array<real*, size> {
      return {&this->function_components[begin + Is](e, q)...};
    }
    (std::make_index_sequence<size>());
  }  // end of getValuesPointers

  template <FunctionalSpaceConcept Space, size_type N, bool is_mutable>
  requires(N > 0)  //
      template <size_type begin, size_type size>
      constexpr
      typename ScatteredMemoryAccessFunctionViewBase<Space, N, is_mutable>::
          template ConstValues<size>  //
      ScatteredMemoryAccessFunctionViewBase<
          Space,
          N,
          is_mutable>::getValuesPointers(const size_type i) const  //
      requires((begin + size <= N) && LinearElementSpaceConcept<Space> &&
               (!hasElementWorkspace<Space>)) {
    return [ this, i ]<std::size_t... Is>(std::index_sequence<Is...>)
        ->std::array<const real*, size> {
      return {&this->function_components[begin + Is](i)...};
    }
    (std::make_index_sequence<size>());
  }  // end of getValuesPointers

  template <FunctionalSpaceConcept Space, size_type N, bool is_mutable>
  requires(N > 0)  //
      template <size_type begin, size_type size>
      constexpr
      typename ScatteredMemoryAccessFunctionViewBase<Space, N, is_mutable>::
          template ConstValues<size>  //
      ScatteredMemoryAccessFunctionViewBase<Space, N, is_mutable>::
          getValuesPointers(const size_type e, const size_type q) const  //
      requires((begin + size <= N) && LinearQuadratureSpaceConcept<Space> &&
               (!hasCellWorkspace<Space>)) {
    return [ this, e, q ]<std::size_t... Is>(std::index_sequence<Is...>)
        ->std::array<const real*, size> {
      return {&this->function_components[begin + Is](e, q)...};
    }
    (std::make_index_sequence<size>());
  }  // end of getValuesPointers

  template <FunctionalSpaceConcept Space, size_type N, bool is_mutable>
  requires(N > 0) template <size_type offset>
  constexpr real* ScatteredMemoryAccessFunctionViewBase<
      Space,
      N,
      is_mutable>::getValuePointer(const size_type i)  //
      requires((offset < N) && is_mutable && LinearElementSpaceConcept<Space> &&
               (!hasElementWorkspace<Space>)) {
    return &(this->function_components[offset](i));
  }  // end of getValuePointer

  template <FunctionalSpaceConcept Space, size_type N, bool is_mutable>
  requires(N > 0)  //
      template <size_type offset>
      constexpr real* ScatteredMemoryAccessFunctionViewBase<
          Space,
          N,
          is_mutable>::getValuePointer(const size_type e,
                                       const size_type q)  //
      requires((offset < N) && is_mutable &&
               LinearQuadratureSpaceConcept<Space> &&
               (!hasCellWorkspace<Space>)) {
    return &(this->function_components[offset](e, q));
  }  // end of getValuePointer

  template <FunctionalSpaceConcept Space, size_type N, bool is_mutable>
  requires(N > 0)  //
      template <size_type offset>
      constexpr const real* ScatteredMemoryAccessFunctionViewBase<
          Space,
          N,
          is_mutable>::getValuePointer(const size_type i) const  //
      requires((offset < N) && LinearElementSpaceConcept<Space> &&
               (!hasElementWorkspace<Space>)) {
    return &(this->function_components[offset](i));
  }  // end of getValuePointer

  template <FunctionalSpaceConcept Space, size_type N, bool is_mutable>
  requires(N > 0) template <size_type offset>
  constexpr const real*  //
      ScatteredMemoryAccessFunctionViewBase<Space, N, is_mutable>::
          getValuePointer(const size_type e, const size_type q) const  //
      requires((offset < N) && LinearQuadratureSpaceConcept<Space> &&
               (!hasCellWorkspace<Space>)) {
    return &(this->function_components[offset](e, q));
  }  // end of getValuePointer

}  // end of namespace mgis::function

#endif /* LIB_MGIS_FUNCTION_SCATTEREDMEMORYACCESSFUNCTIONVIEWBASE_IXX */
