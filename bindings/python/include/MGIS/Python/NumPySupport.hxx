/*!
 * \file   bindings/python/include/MGIS/Python/NumPySupport.hxx
 * \brief
 * \author Thomas Helfer
 * \date   07/11/2018
 * \copyright Copyright (C) 2018-present CEA.
 * Use, modification and distribution are subject
 * to one of the following licences:
 * - GNU Lesser General Public License (LGPL), Version 3.0. (See accompanying
 *   file LICENCE-GNU-LGPL)
 * - CECILL-C,  Version 1.0 (See accompanying files
 *   CeCILL-C_V1-en.txt and CeCILL-C_V1-fr.txt).
 */

#ifndef LIB_MGIS_PYTHON_NUMPYSUPPORT_HXX
#define LIB_MGIS_PYTHON_NUMPYSUPPORT_HXX

#include <span>
#include <memory>
#include <vector>
#include <pybind11/pybind11.h>
#include <pybind11/numpy.h>
#include "MGIS/Config.hxx"

namespace mgis::python {

  /*!
   * \brief create a 1D-ndarray object from a vector.
   * The ndarray does not own the data, the lifetime of which is handled by
   * the vector.
   * \param[in] v: values
   * \param[in] base: object owning the values, kept alive by the ndarray
   */
  pybind11::array_t<double> wrapInNumPyArray(std::span<double>&,
                                             pybind11::handle);
  /*!
   * \brief create a 1D-ndarray object from a vector.
   * The ndarray does not own the data, the lifetime of which is handled by
   * the vector.
   * \param[in] v: vector holding the values
   * \param[in] base: object owning the values, kept alive by the ndarray
   */
  pybind11::array_t<double> wrapInNumPyArray(std::vector<double>&,
                                             pybind11::handle);
  /*!
   * \brief create a 2D-ndarray object from a vector.
   * The ndarray does not own the data, the lifetime of which is handled by
   * the vector.
   * \param[in] v: values
   * \param[in] nc: number of columns
   * \param[in] base: object owning the values, kept alive by the ndarray
   */
  pybind11::array_t<double> wrapInNumPyArray(std::span<double>&,
                                             const mgis::size_type,
                                             pybind11::handle);
  /*!
   * \brief create a 2D-ndarray object from a vector.
   * The ndarray does not own the data, the lifetime of which is handled by
   * the vector.
   * \param[in] v: vector holding the values
   * \param[in] nc: number of columns
   * \param[in] base: object owning the values, kept alive by the ndarray
   */
  pybind11::array_t<double> wrapInNumPyArray(std::vector<double>&,
                                             const mgis::size_type,
                                             pybind11::handle);
  /*!
   * \brief create a 3D-ndarray object from a vector.
   * The ndarray does not own the data, the lifetime of which is handled by
   * the vector.
   * \param[in] v: values
   * \param[in] nl: number of line
   * \param[in] nc: number of columns
   * \param[in] base: object owning the values, kept alive by the ndarray
   */
  pybind11::array_t<double> wrapInNumPyArray(std::span<double>&,
                                             const mgis::size_type,
                                             const mgis::size_type,
                                             pybind11::handle);
  /*!
   * \brief create a 3D-ndarray object from a vector.
   * The ndarray does not own the data, the lifetime of which is handled by
   * the vector.
   * \param[in] v: vector holding the values
   * \param[in] nl: number of line
   * \param[in] nc: number of columns
   * \param[in] base: object owning the values, kept alive by the ndarray
   */
  pybind11::array_t<double> wrapInNumPyArray(std::vector<double>&,
                                             const mgis::size_type,
                                             const mgis::size_type,
                                             pybind11::handle);

  /*!
   * \return a view of the values of the given array, which is only valid as
   * long as this array: an object converted for the call shall be held by the
   * caller as long as the view is used.
   * \param[in] a: one dimensional and contiguous array
   */
  std::span<mgis::real> mgis_convert_to_span(const pybind11::array_t<double>&);
  /*!
   * \brief convert an object into an array holding the buffer exported by this
   * object, if any. An exception is thrown if the object is converted into a
   * copy, unless it is empty.
   * \param[in] o: object
   */
  pybind11::array_t<double> mgis_convert_to_array_without_copy(
      const pybind11::object&);
  /*!
   * \brief convert an object in which values are written into an array holding
   * the buffer exported by this object, if any. Contrary to the object, this
   * array protects the values from a reallocation.
   * An exception is thrown if the object is converted into a copy, in which
   * the written values would be lost, or if the object is read-only.
   * \param[in] o: object
   */
  pybind11::array_t<double> mgis_convert_to_mutable_array(
      const pybind11::object&);
  /*!
   * \return true if the given object is a number, as accepted by the functions
   * taking a floating point value (a numpy scalar, a Decimal, a 0D array,
   * etc.), and not an array of values
   * \param[in] o: object
   */
  bool mgis_is_scalar(const pybind11::object&);
  /*!
   * \return the value of the given number
   * \param[in] o: object for which `mgis_is_scalar` is true
   * \note a number without floating point value (a complex, a too large
   * integer) raises a `TypeError`, as given to a function taking a floating
   * point value
   */
  mgis::real mgis_convert_to_real(const pybind11::object&);
  /*!
   * \return an object owning the given python object, to be shared with the
   * `C++` object using the memory of this python object: the python object is
   * released when the last copy of the owner is destroyed, which may be done
   * by a thread which does not hold the GIL.
   * \param[in] o: python object
   */
  std::shared_ptr<void> mgis_make_owner(pybind11::object);
  /*!
   * \return a python object sharing the given owner, to be used as the base
   * of an array wrapping the memory of this owner
   * \param[in] o: owner
   */
  pybind11::object mgis_make_base(const std::shared_ptr<void>&);
  /*!
   * \brief bind an object given to an initializer, in which values are
   * written after the call. The converted array is held by the given owner.
   * The previous owner is released once the view is replaced, as its release
   * may run python code using the initializer.
   *
   * An exception is thrown if the object is empty, as an empty array means
   * that no array is given to the initializer, so the object would be
   * silently ignored.
   * \param[out] view: view of the values of the converted array
   * \param[in, out] owner: owner of the converted array
   * \param[in] o: object
   */
  void mgis_bind_array(std::span<mgis::real>&,
                       std::shared_ptr<void>&,
                       const pybind11::object&);

}  // end of namespace mgis::python

#endif /* LIB_MGIS_PYTHON_NUMPYSUPPORT_HXX */
