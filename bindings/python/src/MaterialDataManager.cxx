/*!
 * \file   MaterialDataManager.cxx
 * \brief
 * \author Thomas Helfer
 * \date   10/11/2018
 * \copyright Copyright (C) 2018-present CEA.
 * Use, modification and distribution are subject
 * to one of the following licences:
 * - GNU Lesser General Public License (LGPL), Version 3.0. (See accompanying
 *   file LICENCE-GNU-LGPL)
 * - CECILL-C,  Version 1.0 (See accompanying files
 *   CeCILL-C_V1-en.txt and CeCILL-C_V1-fr.txt).
 */

#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include "MGIS/Python/NumPySupport.hxx"
#include "MGIS/Behaviour/Behaviour.hxx"
#include "MGIS/Behaviour/MaterialDataManager.hxx"

void declareMaterialDataManager(pybind11::module_&);

static void MaterialDataManagerInitializer_bindTangentOperator(
    mgis::behaviour::MaterialDataManagerInitializer& i,
    const pybind11::object& K) {
  mgis::python::mgis_bind_array(i.K, i.K_owner, K);
}  // end of MaterialDataManagerInitializer_bindTangentOperator

static void MaterialDataManagerInitializer_bindSpeedOfSound(
    mgis::behaviour::MaterialDataManagerInitializer& i,
    const pybind11::object& vs) {
  mgis::python::mgis_bind_array(i.speed_of_sound, i.speed_of_sound_owner, vs);
}  // end of MaterialDataManagerInitializer_bindSpeedOfSound

static void MaterialDataManager_useExternalArrayOfTangentOperatorBlocks(
    mgis::behaviour::MaterialDataManager& m, const pybind11::object& K) {
  // the array holds the export of the buffer of the object
  const auto a = mgis::python::mgis_convert_to_mutable_array(K);
  m.useExternalArrayOfTangentOperatorBlocks(
      mgis::python::mgis_convert_to_span(a), mgis::python::mgis_make_owner(a));
}  // end of MaterialDataManager_useExternalArrayOfTangentOperatorBlocks

static void MaterialDataManager_useExternalArrayOfSpeedOfSounds(
    mgis::behaviour::MaterialDataManager& m, const pybind11::object& vs) {
  // the array holds the export of the buffer of the object
  const auto a = mgis::python::mgis_convert_to_mutable_array(vs);
  m.useExternalArrayOfSpeedOfSounds(mgis::python::mgis_convert_to_span(a),
                                    mgis::python::mgis_make_owner(a));
}  // end of MaterialDataManager_useExternalArrayOfSpeedOfSounds

/*!
 * \return the object kept alive by an array wrapping values of a material
 * data manager: the owner of the external memory, if any, so that the array
 * stays valid once the manager has released this memory, or the manager
 * \param[in] self: material data manager
 * \param[in] o: owner of the external memory, if any
 */
static pybind11::object MaterialDataManager_getBase(
    const pybind11::object& self, const std::shared_ptr<void>& o) {
  if (o != nullptr) {
    return mgis::python::mgis_make_base(o);
  }
  return self;
}  // end of MaterialDataManager_getBase

static pybind11::object MaterialDataManager_getK(pybind11::object self) {
  auto& d = self.cast<mgis::behaviour::MaterialDataManager&>();
  const auto base = MaterialDataManager_getBase(self, d.K_owner);
  if (d.b.to_blocks.size() == 1u) {
    const auto nl =
        getVariableSize(d.b.to_blocks.front().second, d.b.hypothesis);
    const auto nc =
        getVariableSize(d.b.to_blocks.front().first, d.b.hypothesis);
    return mgis::python::wrapInNumPyArray(d.K, nc, nl, base);
  }
  const auto s = getTangentOperatorArraySize(d.b);
  return mgis::python::wrapInNumPyArray(d.K, s, base);
}  // end of MaterialDataManager_getK

static pybind11::object MaterialDataManager_getSpeedOfSound(
    pybind11::object self) {
  auto& d = self.cast<mgis::behaviour::MaterialDataManager&>();
  return mgis::python::wrapInNumPyArray(
      d.speed_of_sound,
      MaterialDataManager_getBase(self, d.speed_of_sound_owner));
}  // end of MaterialDataManager_getSpeedOfSound

static pybind11::array_t<double>
MaterialDataManager_allocatePostProcessingVariables(
    const mgis::behaviour::MaterialDataManager& m, const std::string& n) {
  const auto v = mgis::behaviour::allocatePostProcessingVariables(m, n);
  return pybind11::array_t<double>(static_cast<pybind11::ssize_t>(v.size()),
                                   v.data());
}  // end of MaterialDataManager_allocatePostProcessingVariables

void declareMaterialDataManager(pybind11::module_& m) {
  using namespace pybind11::literals;
  using mgis::size_type;
  using mgis::behaviour::Behaviour;
  using mgis::behaviour::MaterialDataManager;
  using mgis::behaviour::MaterialDataManagerInitializer;
  using mgis::behaviour::UpdateArguments;
  // pointers to free functions to disambiguate the function resolution
  void (*ptr_update)(MaterialDataManager&) = &mgis::behaviour::update;
  void (*ptr_update2)(MaterialDataManager&, const UpdateArguments&) =
      &mgis::behaviour::update;
  void (*ptr_revert)(MaterialDataManager&) = &mgis::behaviour::revert;
  // exporting the UpdateArguments class
  pybind11::class_<UpdateArguments>(m, "UpdateArguments")
      .def(pybind11::init([](const bool b) { return UpdateArguments{b}; }),
           pybind11::arg("zero_tangent_operator_blocks").none(false) = true)
      .def_readonly("zero_tangent_operator_blocks",
                    &UpdateArguments::zero_tangent_operator_blocks,
                    "boolean stating if the tangent operator blocks must be "
                    "zeroed");
  // exporting the MaterialDataManager class
  pybind11::class_<MaterialDataManagerInitializer>(
      m, "MaterialDataManagerInitializer")
      .def(pybind11::init<>())
      .def_readonly("s0", &MaterialDataManagerInitializer::s0,
                    "initializer of the state at the beginning of the time "
                    "step")
      .def_readonly("s1", &MaterialDataManagerInitializer::s1,
                    "initializer of the state at the end of the time step")
      .def("bindTangentOperator",
           &MaterialDataManagerInitializer_bindTangentOperator, "K"_a,
           "use the given array to store the tangent operator blocks")
      .def("bindSpeedOfSound", &MaterialDataManagerInitializer_bindSpeedOfSound,
           "speed_of_sound"_a,
           "use the given array to store the speed of sounds");
  // exporting the MaterialDataManager class. A member function pointer without
  // named argument is not used, as None would be accepted as the object
  pybind11::class_<MaterialDataManager>(m, "MaterialDataManager")
      .def(pybind11::init<const Behaviour&, const size_type>(),
           pybind11::keep_alive<1, 2>())
      .def(pybind11::init<const Behaviour&, const size_type,
                          const MaterialDataManagerInitializer&>(),
           pybind11::keep_alive<1, 2>())
      .def("setThreadSafe", &MaterialDataManager::setThreadSafe,
           "thread_safe"_a,
           "specify if various operations performed by the MaterialDataManager "
           "(memory allocations) shall be protected by a mutex")
      .def(
          "allocateArrayOfTangentOperatorBlocks",
          [](MaterialDataManager& d) {
            d.allocateArrayOfTangentOperatorBlocks();
          },
          "allocate the tangent operator blocks")
      .def("useExternalArrayOfTangentOperatorBlocks",
           &MaterialDataManager_useExternalArrayOfTangentOperatorBlocks, "K"_a,
           "use an externally defined array to store the tangent operator "
           "blocks")
      .def(
          "releaseArrayOfTangentOperatorBlocks",
          [](MaterialDataManager& d) {
            d.releaseArrayOfTangentOperatorBlocks();
          },
          "release the arrays of tangent operator blocks")
      .def(
          "allocateArrayOfSpeedOfSounds",
          [](MaterialDataManager& d) { d.allocateArrayOfSpeedOfSounds(); },
          "allocate the array of speed of sounds")
      .def("useExternalArrayOfSpeedOfSounds",
           &MaterialDataManager_useExternalArrayOfSpeedOfSounds,
           "speed_of_sound"_a,
           "use an externally defined array to store the speed of sounds")
      .def(
          "releaseArrayOfSpeedOfSounds",
          [](MaterialDataManager& d) { d.releaseArrayOfSpeedOfSounds(); },
          "release the array of speed of sounds")
      .def_readonly("n", &MaterialDataManager::n)
      .def_readonly("number_of_integration_points", &MaterialDataManager::n)
      .def_readwrite("rdt", &MaterialDataManager::rdt,
                     "maximal time step increase factor that the behaviour\n"
                     "may propose")
      .def_readonly("s0", &MaterialDataManager::s0)
      .def_readonly("s1", &MaterialDataManager::s1)
      .def_property_readonly("K", &MaterialDataManager_getK)
      .def_readonly("K_stride", &MaterialDataManager::K_stride,
                    "size of the tangent operator blocks for one integration "
                    "point")
      .def_property_readonly("speed_of_sound",
                             &MaterialDataManager_getSpeedOfSound)
      .def("update", ptr_update)
      .def("update", ptr_update2)
      .def("revert", ptr_revert);
  // free functions
  m.def("update", ptr_update, "manager"_a);
  m.def("update", ptr_update2, "manager"_a, "arguments"_a);
  m.def("revert", ptr_revert, "manager"_a);
  m.def("allocatePostProcessingVariables",
        &MaterialDataManager_allocatePostProcessingVariables, "manager"_a,
        "name"_a,
        "return an array able to hold the results of the given "
        "post-processing for all the integration points");

}  // end of declareMaterialDataManager
