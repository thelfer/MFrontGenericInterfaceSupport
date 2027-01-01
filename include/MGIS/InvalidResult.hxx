/*!
 * \file   MGIS/InvalidResult.hxx
 * \brief  This file declares the `InvalidResult` class.
 * \date   15/11/2022
 * \copyright Copyright (C) 2018-present CEA.
 * Use, modification and distribution are subject
 * to one of the following licences:
 * - GNU Lesser General Public License (LGPL), Version 3.0. (See accompanying
 *   file LICENCE-GNU-LGPL)
 * - CECILL-C,  Version 1.0 (See accompanying files
 *   CeCILL-C_V1-en.txt and CeCILL-C_V1-fr.txt).
 */

#ifndef LIB_MGIS_INVALIDRESULT_HXX
#define LIB_MGIS_INVALIDRESULT_HXX 1

#include <memory>
#include <cassert>
#include <optional>
#include "MGIS/Config.hxx"

namespace mgis::internal {

  /*!
   * \brief metafunction returning an invalid value associated with a type
   *
   * The InvalidResult class can be converted to any type for which this
   * class is specialized.
   *
   * Specialisation of this class must expose:
   *
   * - a public static constexpr data member named `isSpecialized` egal to true.
   * - a public static constexpr method named `getValue` returning the invalid
   * value.
   */
  template <typename Type>
  struct InvalidValueTraits {
    //
    static constexpr bool isSpecialized = false;
  };

  /*!
   * \brief metafunction allowing returning a value from an optional-like type
   * or void for boolean values
   *
   * - a public static constexpr data member named `isSpecialized` egal to true.
   * - a public static constexpr method named `deference` taking an r-value
   *   reference to an optional-like and returning its value.
   */
  template <typename Type>
  struct OptionalTraits {
    //
    static constexpr bool isSpecialized = false;
  };

  //! \brief partial specialisation for boolean values
  template <>
  struct OptionalTraits<bool> {
    static constexpr bool isSpecialized = true;
    static constexpr void deference(const bool) MGIS_NOEXCEPT {}
  };

  //! \brief partial specialisation for std::optional values
  template <typename T>
  struct OptionalTraits<std::optional<T>> {
    static constexpr bool isSpecialized = true;
    static constexpr T deference(std::optional<T>&& v) noexcept(
        std::is_nothrow_move_constructible_v<T>)
      requires(!std::is_pointer_v<T>)
    {
      assert(v.has_value());
      return std::move(*v);
    }
    static constexpr T deference(std::optional<T>&& v) MGIS_NOEXCEPT
      requires(std::is_pointer_v<T>)
    {
      assert(v.has_value());
      return *v;
    }
  };

}  // end of namespace mgis::internal

namespace mgis {

  /*!
   * \brief a class convertible to many values used as invalid result.
   *
   * This class has been designed to make the `MGIS_TRY*` macros
   * compatible with any function/methods respecting the guideline
   * of error handling.
   *
   * Internally, these macros can return an object of the
   * `InvalidResult` type when an error is detected, which will be
   * automatically converted to the return type of the current
   * function/method.
   */
  struct InvalidResult {
    /*!
     * \brief conversion to the invalid value to any type for which
     * a specialisation of the InvalidValue class exists
     */
    template <typename Type>
        [[nodiscard]] constexpr operator Type() && MGIS_NOEXCEPT
          requires(internal::InvalidValueTraits<Type>::isSpecialized);
    //! \brief implicit conversion to std::optional<bool>
    [[nodiscard]] constexpr operator std::optional<bool>() && MGIS_NOEXCEPT;

  };  // end of struct InvalidResult
  /*!
   * \return false
   * \param[in] v: value
   */
  [[nodiscard]] constexpr bool isInvalid(const InvalidResult&) MGIS_NOEXCEPT;
  /*!
   * \return if the given boolean is true
   * \param[in] b: value
   */
  [[nodiscard]] constexpr bool isInvalid(const bool) MGIS_NOEXCEPT;
  /*!
   * \return if the given optional is invalid (does not contain an object)
   * \param[in] o: optional value
   */
  template <typename T>
  [[nodiscard]] constexpr bool isInvalid(const std::optional<T>&) MGIS_NOEXCEPT;
  /*!
   * \return if the given pointer is null (i.e. is empty)
   * \param[in] p: pointer
   */
  template <typename T>
  [[nodiscard]] constexpr bool isInvalid(T* const) MGIS_NOEXCEPT;
  /*!
   * \return if the given std::unique_ptr is invalid (i.e. is empty)
   * \param[in] p: pointer
   */
  template <typename T>
  [[nodiscard]] constexpr bool isInvalid(const std::unique_ptr<T>&)
      MGIS_NOEXCEPT;
  /*!
   * \return if the given std::shared_ptr is invalid (i.e. is empty)
   * \param[in] p: pointer
   */
  template <typename T>
  [[nodiscard]] constexpr bool isInvalid(const std::shared_ptr<T>&)
      MGIS_NOEXCEPT;
  /*!
   * \return if one of the given objects is invalid
   * \param[in] o: objects tested
   */
  [[nodiscard]] constexpr bool areInvalid(const auto&...) MGIS_NOEXCEPT;
  /*!
   * \return if the given object is valid
   * \param[in] o: object tested
   */
  [[nodiscard]] constexpr bool isValid(const auto&) MGIS_NOEXCEPT;
  /*!
   * \return if all the given objects are valid
   * \param[in] o: objects tested
   */
  [[nodiscard]] constexpr bool areValid(const auto&...) MGIS_NOEXCEPT;

}  // end of namespace mgis

#include "MGIS/InvalidResult.ixx"

#endif /* LIB_MGIS_INVALIDRESULT_HXX */
