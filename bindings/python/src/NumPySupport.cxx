/*!
 * \file   NumPySupport.cxx
 * \brief
 * \author Thomas Helfer
 * \date   08/11/2018
 * \copyright Copyright (C) 2018-present CEA.
 * Use, modification and distribution are subject
 * to one of the following licences:
 * - GNU Lesser General Public License (LGPL), Version 3.0. (See accompanying
 *   file LICENCE-GNU-LGPL)
 * - CECILL-C,  Version 1.0 (See accompanying files
 *   CeCILL-C_V1-en.txt and CeCILL-C_V1-fr.txt).
 */

#include <cstdint>
#include <utility>
#include "MGIS/Raise.hxx"
#include "MGIS/Python/NumPySupport.hxx"

namespace mgis::python {

  pybind11::array_t<double> wrapInNumPyArray(std::span<double>& v,
                                             pybind11::handle base) {
    return pybind11::array_t<double>({v.size()}, {sizeof(double)}, v.data(),
                                     base);
  }  // end of wrapInNumPyArray

  pybind11::array_t<double> wrapInNumPyArray(std::vector<double>& v,
                                             pybind11::handle base) {
    auto view = std::span<double>(v);
    return wrapInNumPyArray(view, base);
  }  // end of wrapInNumPyArray

  pybind11::array_t<double> wrapInNumPyArray(std::span<double>& v,
                                             const size_type nc,
                                             pybind11::handle base) {
    if (nc == 0) {
      return pybind11::array_t<double>();
    }
    return pybind11::array_t<double>(
        {v.size() / nc, nc}, /* Buffer dimensions */
        {nc * sizeof(double), sizeof(double)}, v.data(), base);
  }  // end of wrapInNumPyArray

  pybind11::array_t<double> wrapInNumPyArray(std::vector<double>& v,
                                             const size_type nc,
                                             pybind11::handle base) {
    auto view = std::span<double>(v);
    return wrapInNumPyArray(view, nc, base);
  }  // end of wrapInNumPyArray

  pybind11::array_t<double> wrapInNumPyArray(std::span<double>& v,
                                             const size_type nl,
                                             const size_type nc,
                                             pybind11::handle base) {
    if ((nc == 0) || (nl == 0)) {
      return pybind11::array_t<double>();
    }
    return pybind11::array_t<double>(
        {v.size() / (nc * nl), nl, nc},
        {(nc * nl) * sizeof(double), nc * sizeof(double), sizeof(double)},
        v.data(), base);
  }  // end of wrapInNumPyArray

  pybind11::array_t<double> wrapInNumPyArray(std::vector<double>& v,
                                             const size_type nl,
                                             const size_type nc,
                                             pybind11::handle base) {
    auto view = std::span<double>(v);
    return wrapInNumPyArray(view, nl, nc, base);
  }  // end of wrapInNumPyArray

  std::span<mgis::real> mgis_convert_to_span(
      const pybind11::array_t<double>& o) {
    const auto i = o.request();
    if (i.ndim != 1) {
      mgis::raise("convert_to_span: expected one dimensional array");
    }
    if ((i.size > 1) &&
        (i.strides[0] != static_cast<pybind11::ssize_t>(sizeof(double)))) {
      mgis::raise("convert_to_span: expected a contiguous array");
    }
    // the address of an empty array is not meaningful
    if ((i.size != 0) &&
        (reinterpret_cast<std::uintptr_t>(i.ptr) % alignof(double) != 0)) {
      mgis::raise("convert_to_span: expected an aligned array");
    }
    return {static_cast<double*>(i.ptr), static_cast<mgis_size_type>(i.size)};
  }  // end of mgis_convert_to_span

  pybind11::array_t<double> mgis_convert_to_array_without_copy(
      const pybind11::object& o) {
    auto a = pybind11::array_t<double>(o);
    // the values written in a converted copy would be lost. Two empty arrays
    // never share memory.
    if ((!a.is(o)) && (a.size() != 0) &&
        (!pybind11::module_::import("numpy")
              .attr("may_share_memory")(a, o)
              .cast<bool>())) {
      mgis::raise(
          "convert_to_span: expected an array of float64 values "
          "(the object is converted into a copy, which can't be used)");
    }
    return a;
  }  // end of mgis_convert_to_array_without_copy

  pybind11::array_t<double> mgis_convert_to_mutable_array(
      const pybind11::object& o) {
    auto a = mgis_convert_to_array_without_copy(o);
    if (!a.writeable()) {
      mgis::raise("convert_to_span: expected a writable array");
    }
    return a;
  }  // end of mgis_convert_to_mutable_array

  bool mgis_is_scalar(const pybind11::object& o) {
    if (pybind11::isinstance<pybind11::float_>(o) ||
        pybind11::isinstance<pybind11::int_>(o)) {
      return true;
    }
    return (PyNumber_Check(o.ptr()) != 0) &&
           (pybind11::module_::import("numpy").attr("ndim")(o).cast<int>() ==
            0);
  }  // end of mgis_is_scalar

  mgis::real mgis_convert_to_real(const pybind11::object& o) {
    try {
      return pybind11::cast<mgis::real>(o);
    } catch (const pybind11::cast_error&) {
      throw pybind11::type_error(
          "the given number can't be converted to a floating point value");
    }
  }  // end of mgis_convert_to_real

  std::shared_ptr<void> mgis_make_owner(pybind11::object o) {
    return std::shared_ptr<void>(new pybind11::object(std::move(o)),
                                 [](void* const p) {
                                   const pybind11::gil_scoped_acquire gil;
                                   delete static_cast<pybind11::object*>(p);
                                 });
  }  // end of mgis_make_owner

  pybind11::object mgis_make_base(const std::shared_ptr<void>& o) {
    auto p = std::make_unique<std::shared_ptr<void>>(o);
    auto c = pybind11::capsule(p.get(), [](void* const ptr) {
      delete static_cast<std::shared_ptr<void>*>(ptr);
    });
    p.release();
    return c;
  }  // end of mgis_make_base

  void mgis_bind_array(std::span<mgis::real>& view,
                       std::shared_ptr<void>& owner,
                       const pybind11::object& o) {
    const auto a = mgis_convert_to_mutable_array(o);
    const auto values = mgis_convert_to_span(a);
    if (values.empty()) {
      mgis::raise(
          "convert_to_span: an empty array can't be bound "
          "(it would be silently ignored)");
    }
    // the array holds the export of the buffer of the object. The previous
    // owner is released at the end of this function, once the view is replaced
    const auto previous = std::exchange(owner, mgis_make_owner(a));
    view = values;
  }  // end of mgis_bind_array

}  // end of namespace mgis::python
