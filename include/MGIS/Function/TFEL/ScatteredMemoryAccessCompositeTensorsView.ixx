/*!
 * \file   MGIS/Function/TFEL/ScatteredMemoryAccessCompositeTensorsView.ixx
 * \brief  File which contains the implementation of the
 * `ScatteredMemoryAccessCompositeTensorsView` class declared in
 * `MGIS/Function/TFEL/ScatteredMemoryAccessCompositeTensorsView.hxx`.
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

#ifndef LIB_MGIS_FUNCTION_TFEL_SCATTEREDMEMORYACCESSCOMPOSITETENSORSVIEW_IXX
#define LIB_MGIS_FUNCTION_TFEL_SCATTEREDMEMORYACCESSCOMPOSITETENSORSVIEW_IXX

namespace mgis::function {

  // the `get` member function dispatches at compile time: a scalar value is
  // returned as a reference to the value of the corresponding component, a
  // tensorial object as a scattered view built from the addresses of the
  // values of its components at the given integration point
  template <FunctionalSpaceConcept Space, size_type N, bool is_mutable>
  requires(N > 0)  //
      template <size_type begin, ScalarOrTensorConcept ValueType>
      constexpr
      typename ScatteredMemoryAccessCompositeTensorsView<Space, N, is_mutable>::
          template MutableValues<ValueType>  //
      ScatteredMemoryAccessCompositeTensorsView<Space,
                                                N,
                                                is_mutable>::get(const size_type
                                                                     i)  //
      requires((begin + internals::CompileTimeSize<ValueType>::value <= N) &&
               is_mutable && LinearElementSpaceConcept<Space>) {
    if constexpr (std::same_as<real, ValueType>) {
      const auto ptr = this->template getValuePointer<begin>(i);
      return ptr[0];
    } else {
      return tfel::math::ScatteredView<ValueType>(
          this->template getValuesPointers<
              begin, internals::CompileTimeSize<ValueType>::value>(i));
    }
  }  // end of get

  template <FunctionalSpaceConcept Space, size_type N, bool is_mutable>
  requires(N > 0)  //
      template <size_type begin, ScalarOrTensorConcept ValueType>
      constexpr
      typename ScatteredMemoryAccessCompositeTensorsView<Space, N, is_mutable>::
          template MutableValues<ValueType>  //
      ScatteredMemoryAccessCompositeTensorsView<Space, N, is_mutable>::get(
          const size_type e,
          const size_type q)  //
      requires((begin + internals::CompileTimeSize<ValueType>::value <= N) &&
               is_mutable && LinearQuadratureSpaceConcept<Space>) {
    if constexpr (std::same_as<real, ValueType>) {
      const auto ptr = this->template getValuePointer<begin>(e, q);
      return ptr[0];
    } else {
      return tfel::math::ScatteredView<ValueType>(
          this->template getValuesPointers<
              begin, internals::CompileTimeSize<ValueType>::value>(e, q));
    }
  }  // end of get

  template <FunctionalSpaceConcept Space, size_type N, bool is_mutable>
  requires(N > 0)  //
      template <size_type begin, ScalarOrTensorConcept ValueType>
      constexpr
      typename ScatteredMemoryAccessCompositeTensorsView<Space, N, is_mutable>::
          template ConstValues<ValueType>  //
      ScatteredMemoryAccessCompositeTensorsView<
          Space,
          N,
          is_mutable>::get(const size_type i) const  //
      requires((begin + internals::CompileTimeSize<ValueType>::value <= N) &&
               LinearElementSpaceConcept<Space>) {
    if constexpr (std::same_as<real, ValueType>) {
      const auto ptr = this->template getValuePointer<begin>(i);
      return ptr[0];
    } else {
      return tfel::math::ScatteredView<const ValueType>(
          this->template getValuesPointers<
              begin, internals::CompileTimeSize<ValueType>::value>(i));
    }
  }  // end of get

  template <FunctionalSpaceConcept Space, size_type N, bool is_mutable>
  requires(N > 0)  //
      template <size_type begin, ScalarOrTensorConcept ValueType>
      constexpr
      typename ScatteredMemoryAccessCompositeTensorsView<Space, N, is_mutable>::
          template ConstValues<ValueType>  //
      ScatteredMemoryAccessCompositeTensorsView<Space, N, is_mutable>::get(
          const size_type e,
          const size_type q) const  //
      requires((begin + internals::CompileTimeSize<ValueType>::value <= N) &&
               LinearQuadratureSpaceConcept<Space>) {
    if constexpr (std::same_as<real, ValueType>) {
      const auto ptr = this->template getValuePointer<begin>(e, q);
      return ptr[0];
    } else {
      return tfel::math::ScatteredView<const ValueType>(
          this->template getValuesPointers<
              begin, internals::CompileTimeSize<ValueType>::value>(e, q));
    }
  }  // end of get

}  // namespace mgis::function

#endif /* LIB_MGIS_FUNCTION_TFEL_SCATTEREDMEMORYACCESSCOMPOSITETENSORSVIEW_IXX \
        */
