/*!
 * \file   MGIS/Function/TFEL/DataView.hxx
 * \brief  This file specializes the `IsDataView` class for TFEL's types,
 *         which all view values owned by other objects
 * \author Thomas Helfer
 * \date   02/10/2026
 * \copyright Copyright (C) 2018-present CEA.
 * Use, modification and distribution are subject
 * to one of the following licences:
 * - GNU Lesser General Public License (LGPL), Version 3.0. (See accompanying
 *   file LICENCE-GNU-LGPL)
 * - CECILL-C,  Version 1.0 (See accompanying files
 *   CeCILL-C_V1-en.txt and CeCILL-C_V1-fr.txt).
 */

#ifndef LIB_MGIS_FUNCTION_TFEL_DATAVIEW_HXX
#define LIB_MGIS_FUNCTION_TFEL_DATAVIEW_HXX

#include "TFEL/Math/Forward/qt.hxx"
#include "TFEL/Math/Array/View.hxx"
#include "TFEL/Math/Array/ScatteredView.hxx"
#include "TFEL/Math/Array/StridedView.hxx"
#include "MGIS/Function/DataViewConcept.hxx"

namespace mgis::function::internals {

  /*!
   * \brief partial specialisation for `tfel::math::qt_ref`, a quantity which
   * wraps a mutable reference to a value owned by another object
   *
   * \tparam UnitType: unit of the quantity
   * \tparam ValueType: numeric type of the referred value
   */
  template <::tfel::math::unit::UnitConcept UnitType,
            ::tfel::math::StandardArithmeticTypeConcept ValueType>
  struct IsDataView<::tfel::math::qt_ref<UnitType, ValueType>>
      : std::true_type {};

  /*!
   * \brief partial specialisation for `tfel::math::const_qt_ref`, a quantity
   * which wraps a read-only reference to a value owned by another object
   *
   * \tparam UnitType: unit of the quantity
   * \tparam ValueType: numeric type of the referred value
   */
  template <::tfel::math::unit::UnitConcept UnitType,
            ::tfel::math::StandardArithmeticTypeConcept ValueType>
  struct IsDataView<::tfel::math::const_qt_ref<UnitType, ValueType>>
      : std::true_type {};

  /*!
   * \brief partial specialisation for `tfel::math::View`, a view of a
   * mathematical object which may use a non contiguous indexing policy
   *
   * \tparam MappedType: type of the mathematical object viewed
   * \tparam IndexingPolicyType: policy used to address the values of the
   * viewed object
   */
  template <typename MappedType, typename IndexingPolicyType>
  struct IsDataView<::tfel::math::View<MappedType, IndexingPolicyType>>
      : std::true_type {};

  /*!
   * \brief partial specialisation for `tfel::math::ScatteredView`, a view of
   * a mathematical object which stores one pointer per component
   *
   * \tparam MappedType: type of the mathematical object viewed, which must be
   * mappable using a scattered view
   * \tparam IndexingPolicyType: policy used to address the values of the
   * viewed object
   */
  template <
      ::tfel::math::MappableMathObjectUsingScatteredViewConcept MappedType,
      typename IndexingPolicyType>
  struct IsDataView<::tfel::math::ScatteredView<MappedType, IndexingPolicyType>>
      : std::true_type {};

  /*!
   * \brief partial specialisation for `tfel::math::StridedView`, a view of
   * a mathematical object which stores a pointer to the first component and the
   * stride between two successive components
   *
   * \tparam MappedType: type of the mathematical object viewed, which must be
   * mappable using a strided view
   * \tparam IndexingPolicyType: policy used to address the values of the
   * viewed object
   */
  template <
      ::tfel::math::MappableMathObjectUsingScatteredViewConcept MappedType,
      typename IndexingPolicyType>
  struct IsDataView<::tfel::math::StridedView<MappedType, IndexingPolicyType>>
      : std::true_type {};

}  // end of namespace mgis::function::internals

#endif /* LIB_MGIS_FUNCTION_TFEL_DATAVIEW_HXX */
