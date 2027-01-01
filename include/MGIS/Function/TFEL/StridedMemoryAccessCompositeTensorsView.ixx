/*!
 * \file MGIS/Function/TFEL/StridedMemoryAccessCompositeTensorsView.ixx
 * \brief  File which contains the implementation of the
 * `StridedMemoryAccessCompositeTensorsView` class declared in
 * `MGIS/Function/TFEL/StridedMemoryAccessCompositeTensorsView.hxx`.
 * \author Thomas Helfer
 * \date   27/10/2025
 * \copyright Copyright (C) 2018-present CEA.
 * Use, modification and distribution are subject
 * to one of the following licences:
 * - GNU Lesser General Public License (LGPL), Version 3.0. (See accompanying
 *   file LICENCE-GNU-LGPL)
 * - CECILL-C,  Version 1.0 (See accompanying files
 *   CeCILL-C_V1-en.txt and CeCILL-C_V1-fr.txt).
 */

#ifndef LIB_MGIS_FUNCTION_TFEL_STRIDEDMEMORYACCESSCOMPOSITETENSORSVIEW_IXX
#define LIB_MGIS_FUNCTION_TFEL_STRIDEDMEMORYACCESSCOMPOSITETENSORSVIEW_IXX

namespace mgis::function {

  // the `get` member function dispatches at compile time: a scalar value is
  // returned as a reference to the value of the corresponding component, a
  // tensorial object as a strided view built from the address of the first
  // component value at the given integration point, the stride between
  // successive components being equal to the size of the space
  template <FunctionalSpaceConcept Space, size_type N, bool is_mutable>
  requires(N > 0)  //
      template <size_type begin, ScalarOrTensorConcept ValueType>
      constexpr typename StridedMemoryAccessCompositeTensorsView<
          Space,
          N,
          is_mutable>::template MutableValues<ValueType>  //
      StridedMemoryAccessCompositeTensorsView<Space,
                                              N,
                                              is_mutable>::get(const size_type
                                                                   i)  //
      requires((begin + internals::CompileTimeSize<ValueType>::value <= N) &&
               is_mutable && LinearElementSpaceConcept<Space>) {
    const auto ne = getSpaceSize(this->space);
    if constexpr (std::same_as<real, ValueType>) {
      return this->data_pointer[begin * ne + i];
    } else {
      return tfel::math::StridedView<ValueType>(
          this->data_pointer + begin * ne + i, ne);
    }
  }  // end of get

  // for a quadrature space, the offset of the quadrature point is first
  // computed using the `getQuadraturePointOffset` function
  template <FunctionalSpaceConcept Space, size_type N, bool is_mutable>
  requires(N > 0)  //
      template <size_type begin, ScalarOrTensorConcept ValueType>
      constexpr typename StridedMemoryAccessCompositeTensorsView<
          Space,
          N,
          is_mutable>::template MutableValues<ValueType>  //
      StridedMemoryAccessCompositeTensorsView<Space, N, is_mutable>::get(
          const size_type e,
          const size_type q)  //
      requires((begin + internals::CompileTimeSize<ValueType>::value <= N) &&
               is_mutable && LinearQuadratureSpaceConcept<Space>) {
    const auto ne = getSpaceSize(this->space);
    const auto o = getQuadraturePointOffset(this->space, e, q);
    if constexpr (std::same_as<real, ValueType>) {
      return this->data_pointer[begin * ne + o];
    } else {
      return tfel::math::StridedView<ValueType>(
          this->data_pointer + begin * ne + o, ne);
    }
  }  // end of get

  template <FunctionalSpaceConcept Space, size_type N, bool is_mutable>
  requires(N > 0)  //
      template <size_type begin, ScalarOrTensorConcept ValueType>
      constexpr typename StridedMemoryAccessCompositeTensorsView<
          Space,
          N,
          is_mutable>::template ConstValues<ValueType>  //
      StridedMemoryAccessCompositeTensorsView<Space,
                                              N,
                                              is_mutable>::get(const size_type
                                                                   i) const  //
      requires((begin + internals::CompileTimeSize<ValueType>::value <= N) &&
               LinearElementSpaceConcept<Space>) {
    const auto ne = getSpaceSize(this->space);
    if constexpr (std::same_as<real, ValueType>) {
      return this->data_pointer[begin * ne + i];
    } else {
      return tfel::math::StridedView<const ValueType>(
          this->data_pointer + begin * ne + i, ne);
    }
  }  // end of get

  template <FunctionalSpaceConcept Space, size_type N, bool is_mutable>
  requires(N > 0)  //
      template <size_type begin, ScalarOrTensorConcept ValueType>
      constexpr typename StridedMemoryAccessCompositeTensorsView<
          Space,
          N,
          is_mutable>::template ConstValues<ValueType>  //
      StridedMemoryAccessCompositeTensorsView<Space, N, is_mutable>::get(
          const size_type e,
          const size_type q) const  //
      requires((begin + internals::CompileTimeSize<ValueType>::value <= N) &&
               LinearQuadratureSpaceConcept<Space>) {
    const auto ne = getSpaceSize(this->space);
    const auto o = getQuadraturePointOffset(this->space, e, q);
    if constexpr (std::same_as<real, ValueType>) {
      return this->data_pointer[begin * ne + o];
    } else {
      return tfel::math::StridedView<const ValueType>(
          this->data_pointer + begin * ne + o, ne);
    }
  }  // end of get

}  // namespace mgis::function

#endif /* LIB_MGIS_FUNCTION_TFEL_STRIDEDMEMORYACCESSCOMPOSITETENSORSVIEW_IXX \
        */
