/*!
 * \file   VerbosityLevel.cxx
 * \brief  this file declares the python bindings of the verbosity level
 * facilities of the MFEM/MGIS library
 *
 * The bindings of the functions taking an execution context as first argument
 * showcase the bindings machinery: the wrapped versions hide the context and
 * raise exceptions in case of failure, while the raw versions keep the
 * context visible.
 * \author Thomas Helfer
 * \date   20/12/2026
 * \copyright Copyright (C) 2018-present CEA.
 * Use, modification and distribution are subject
 * to one of the following licences:
 * - GNU Lesser General Public License (LGPL), Version 3.0. (See accompanying
 *   file LICENCE-GNU-LGPL)
 * - CECILL-C,  Version 1.0 (See accompanying files
 *   CeCILL-C_V1-en.txt and CeCILL-C_V1-fr.txt).
 */

#include <string_view>
#include <pybind11/stl.h>
#include <pybind11/pybind11.h>
#include "MGIS/Context.hxx"
#include "MGIS/VerbosityLevel.hxx"

void declareVerbosityLevel(pybind11::module_& m);

void declareVerbosityLevel(pybind11::module_& m) {
  using namespace mgis;
  pybind11::enum_<VerbosityLevel>(m, "VerbosityLevel")
      .value("verboseQuiet", mgis::verboseQuiet)
      .value("verboseLevel0", mgis::verboseLevel0)
      .value("verboseLevel1", mgis::verboseLevel1)
      .value("verboseLevel2", mgis::verboseLevel2)
      .value("verboseLevel3", mgis::verboseLevel3)
      .value("verboseDebug", mgis::verboseDebug)
      .value("verboseFull", mgis::verboseFull);

  m.def(
      "getDefaultVerbosityLevel",
      []() { return mgis::getDefaultVerbosityLevel(); },
      "returns the current default value of the verbosity level");

  void (*set_default_verbosity_level)(const VerbosityLevel) =
      &mgis::setDefaultVerbosityLevel;
  m.def("setDefaultVerbosityLevel", set_default_verbosity_level,
        pybind11::arg("level"), "changes the default level of verbosity");

  m.def(
      "setDefaultVerbosityLevel",
      [](std::string_view lvl) {
        auto ctx = Context{};
        auto or_raise = ctx.getThrowingFailureHandler();
        setDefaultVerbosityLevel(ctx, lvl) | or_raise;
      },
      pybind11::arg("level"),
      "changes the default level of verbosity and the verbosity level of the "
      "given string.\n"
      "\n"
      "An exception is raised if the string does not denote a valid "
      "verbosity "
      "level.");

  m.def(
      "convertToVerbosityLevel",
      [](std::string_view lvl) {
        auto ctx = Context{};
        auto or_raise = ctx.getThrowingFailureHandler();
        return convertToVerbosityLevel(ctx, lvl) | or_raise;
      },
      pybind11::arg("level"),
      "returns the verbosity level associated with the given string.\n"
      "\n"
      "An exception is raised if the string does not denote a valid "
      "verbosity "
      "level.");

}  // end of declareVerbosityLevel
