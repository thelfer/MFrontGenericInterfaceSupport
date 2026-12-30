/*!
 * \file   bindings/python/src/Function.cxx
 * \brief
 * \author Thomas Helfer
 * \date   18/11/2025
 * \copyright Copyright (C) 2018-present CEA.
 * Use, modification and distribution are subject
 * to one of the following licences:
 * - GNU Lesser General Public License (LGPL), Version 3.0. (See accompanying
 *   file LICENCE-GNU-LGPL)
 * - CECILL-C,  Version 1.0 (See accompanying files
 *   CeCILL-C_V1-en.txt and CeCILL-C_V1-fr.txt).
 */

#include <limits>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include "MGIS/Raise.hxx"
#include "MGIS/Context.hxx"
#include "MGIS/Python/NumPySupport.hxx"
#include "MGIS/Function/Function.hxx"
#include "MGIS/Function/BasicLinearSpace.hxx"

void declareFunction(pybind11::module_ &);
void declareFunction(pybind11::module_ &m) {
  using namespace pybind11::literals;
  // FunctionView<BasicLinearSpace, FunctionDataLayoutDescription{}, false
  using mgis::real;
  //
  using BasicFunction =
      mgis::function::Function<mgis::function::BasicLinearSpace>;
  //
  using BasicFunctionView = mgis::function::FunctionView<
      mgis::function::BasicLinearSpace,
      mgis::function::FunctionDataLayoutDescription{}, true>;

  pybind11::class_<BasicFunction>(m, "BasicFunction",
                                  pybind11::buffer_protocol())
      .def(
          pybind11::init([](const mgis::size_type n, const mgis::size_type nc) {
            // the buffer would describe more values than the ones allocated
            if ((nc != 0) &&
                (n > std::numeric_limits<mgis::size_type>::max() / nc)) {
              mgis::raise("BasicFunction: too many values");
            }
            const auto s = mgis::function::BasicLinearSpace{n};
            // a failed precondition would abort the interpreter
            auto ctx = mgis::Context{};
            if (!BasicFunction::checkPreconditions(ctx, s, nc)) {
              mgis::raise(ctx.getErrorMessage());
            }
            return BasicFunction(s, nc);
          }),
          "function defined on the given number of elements, with the "
          "given number of components",
          "number_of_elements"_a, "number_of_components"_a)
      .def_buffer([](BasicFunction &f) -> pybind11::buffer_info {
        if (f.getNumberOfComponents() == 1) {
          return pybind11::buffer_info(
              f.data().data(), sizeof(real),
              pybind11::format_descriptor<real>::format(), 1,
              {getSpaceSize(f.getSpace())}, {sizeof(real)});
        }
        return pybind11::buffer_info(
            f.data().data(), sizeof(real),
            pybind11::format_descriptor<real>::format(), 2,
            {getSpaceSize(f.getSpace()), f.getNumberOfComponents()},
            {sizeof(real) * f.getNumberOfComponents(), sizeof(real)});
      });

  pybind11::class_<BasicFunctionView>(m, "BasicFunctionView",
                                      pybind11::buffer_protocol())
      .def(pybind11::init([](const pybind11::array_t<double> &a,
                             const mgis::size_type nc) {
             if (!a.writeable()) {
               mgis::raise("BasicFunctionView: expected a writable array");
             }
             const auto values = mgis::python::mgis_convert_to_span(a);
             if ((nc == 0) || (values.size() % nc != 0)) {
               mgis::raise(
                   "BasicFunctionView: the size of the array is not a "
                   "multiple of the number of components");
             }
             const auto s =
                 mgis::function::BasicLinearSpace{values.size() / nc};
             // a failed precondition would abort the interpreter
             auto ctx = mgis::Context{};
             if (!BasicFunctionView::checkPreconditions(ctx, s, values, nc,
                                                        nc)) {
               mgis::raise(ctx.getErrorMessage());
             }
             return BasicFunctionView(s, values, nc, nc);
           }),
           "view of the given array of float64 values, used without copy, "
           "as a function with the given number of components",
           pybind11::keep_alive<1, 2>(), pybind11::arg("values").noconvert(),
           "number_of_components"_a)
      .def_buffer([](BasicFunctionView &f) -> pybind11::buffer_info {
        if (f.getNumberOfComponents() == 1) {
          return pybind11::buffer_info(
              f.data().data(), sizeof(real),
              pybind11::format_descriptor<real>::format(), 1,
              {getSpaceSize(f.getSpace())}, {sizeof(real) * f.getDataStride()});
        }
        return pybind11::buffer_info(
            f.data().data(), sizeof(real),
            pybind11::format_descriptor<real>::format(), 2,
            {getSpaceSize(f.getSpace()), f.getNumberOfComponents()},
            {sizeof(real) * f.getDataStride(), sizeof(real)});
      });

}  // end of declareFunction
