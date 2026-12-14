---
title: MFrontGenericInterfaceSupport Version 3.2
author: Thomas Helfer
date: 2026
lang: en-EN
numbersections: true
documentclass: article
from: markdown+tex_math_single_backslash
geometry:
  - margin=2cm
papersize: a4
link-citations: true
colorlinks: true
figPrefixTemplate: "$$i$$"
tabPrefixTemplate: "$$i$$"
secPrefixTemplate: "$$i$$"
eqnPrefixTemplate: "($$i$$)"
bibliography: bibliography.bib
---

This version is meant to be used with `TFEL` Version 5.2.

# Known incompatibilities

- `CMake` 3.20 or later is required: the configuration fails with
  `CMake` 3.10 to 3.19, which Version 3.1 accepted.
- `clang` 14 and 15, which compiled Version 3.1, cannot compile this
  version.
- The files installed without component (libraries, headers, `CMake`
  packages) are now in the component `mgis`, and no longer in
  `Unspecified`.
- With a multi-configuration generator (Ninja Multi-Config, Visual
  Studio, Xcode), the optimisation flags (`-O2 -DNDEBUG`, `/O2 -DNDEBUG`
  with Visual Studio) are no longer given to the `Debug` configuration.
- With `TFEL_DIR`, `cmake` runs the tools of this installation of
  `TFEL`, unless `TFELHOME` is defined: a `TFEL` moved after its
  installation requires `TFELHOME` in the environment.
- The `enable-sanitize-options` option now takes the list of the
  sanitizers to enable, for instance `address;undefined`. Passing `ON`
  to this option is now an error, as most sanitizers cannot be
  combined. A value `OFF`, given explicitly or kept in the cache of an
  existing build directory, is still accepted and means that no
  sanitizer is enabled.
- The installed libraries and `python` modules now have an install
  `RPATH`: the library directory of the installation, unless it is a
  system directory, and the directories of the libraries they are
  linked to, such as the `TFEL` and `HDF5` libraries. Without
  `LD_LIBRARY_PATH`, they thus load the libraries of their own
  installation, where the loader previously searched the system
  directories. The values of `CMAKE_INSTALL_RPATH` and
  `CMAKE_INSTALL_RPATH_USE_LINK_PATH` given by the user are kept, and
  the standard `CMAKE_SKIP_INSTALL_RPATH` variable disables this
  install `RPATH`.
- Each `CMake` package (`MFrontGenericInterface`,
  `MFrontGenericInterface-c` and `MFrontGenericInterface-fortran`) now
  has a version file, `<package>ConfigVersion.cmake`, which replaces the
  `mgis-config-version.cmake` file: a version can be requested in
  `find_package`, and is accepted if its major and minor version
  numbers are the ones of the installation. The package files are still
  installed in `share/mgis/cmake`, and forwarding files are installed in
  `lib/cmake/<package>`, where `find_package` looks for them: setting
  `CMAKE_PREFIX_PATH` to the installation prefix is now enough to find
  the packages.
- With `MGIS_APPEND_SUFFIX`, `MGIS_SUFFIX` is now appended to the names
  of the libraries (for instance
  `libMFrontGenericInterface-${MGIS_SUFFIX}.so`), the headers and the
  `fortran` modules are installed in `include/MGIS-${MGIS_SUFFIX}`, the
  forwarding files of the `CMake` packages in
  `lib/cmake/<package>-${MGIS_SUFFIX}`, and the `python` package and
  the `julia` module are named `mgis_${MGIS_SUFFIX}`, where the
  characters `.` and `-` are replaced by `_` (they were named `mgis_`
  whatever the suffix).
- The `rdt` member of the `MaterialDataManager` class, i.e. the maximal
  time step increase factor that the behaviour may propose, is now
  passed to the behaviour by the functions integrating a material data
  manager, which ignored it and always passed `10`. Its default value
  changes from `1` to `10`, so that the results are unchanged for codes
  which never set it, but a code which set it, for instance to `1` to
  forbid any increase of the time step, now gets a time step increase
  factor bounded by this value.
- `isExternalStateVariableUniform`, and the `C` and `fortran` functions
  built on it
  (`mgis_bv_material_state_manager_is_external_state_variable_uniform`
  and `material_state_manager_is_external_state_variable_uniform`), now
  report as uniform an external state variable given by an array
  holding its values once, and not only one given by a single value.
- The `behaviour_data_get_tangent_operator` and
  `material_data_manager_get_tangent_operator` functions of the
  `fortran` bindings now fail if the tangent operator is made of several
  blocks: the blocks are stored one after the other, so they do not form
  the matrix returned by those functions.
- With a rotation matrix, the `mgis.fenics` module no longer rotates in
  place the thermodynamic forces and the tangent operator of the
  material data manager, which stay in the material frame. The
  thermodynamic forces of a behaviour with a single flux were rotated
  in place to the global frame, and the next time step started from
  those values: the results of such computations change.
- Modifiers in `MGIS/Function` now creates a view from a temporary view
  rather than an evaluator. See below for details. In practice, most
  views are also evaluators, so this shall not impact existing user code.
- The `CoalescedMemoryAccessFunctionViewBase`,
  `CoalescedMemoryAccessTensorView` and
  `CoalescedMemoryAccessCompositeTensorsView` classes of `MGIS/Function`
  are renamed `ScatteredMemoryAccessFunctionViewBase`,
  `ScatteredMemoryAccessTensorView` and
  `ScatteredMemoryAccessCompositeTensorsView`. The former names are
  deprecated: they can still be used, but the compilers report their
  usage. They will be removed in Version 4.0. See below for details.
- The headers of `MGIS/Function` depending on `TFEL` are located in the
  `MGIS/Function/TFEL` directory. The headers of Version 3.1 which were
  moved or renamed are deprecated: they can still be included, but emit
  a message at compile-time. They will be removed in Version 4.0. See
  below for details.
- The names and the headers of the views using a strided memory access
  which were used during the development of Version 3.2
  (`StridedCoalescedMemoryAccess...`) are deprecated in the same way.
  See below for details.
- The types of the members `material_properties`, `mass_density` and
  `external_state_variables` of the `MaterialStateManager` class have
  changed to allow the usage of immutable externally allocated memory.
  See below for details.
- The `FunctionDataLayout` class, and thus the `FunctionView` class
  (mutable or not), now rejects at compile time a data layout whose
  size and stride are both fixed and whose size is greater than the
  stride, e.g. `FunctionDataLayoutDescription{.data_size = 4,
  .data_stride = 2}`: with such a layout, the values of two consecutive
  elements overlapped. The same layout given at runtime was already
  rejected by `checkPreconditions`.
- The `LinearElementSpaceConcept` concept now checks that
  `SpaceTraits<SpaceType>::linear_element_indexing` is `true`, as
  documented and as `LinearQuadratureSpaceConcept` does for
  `linear_cell_indexing`, instead of only checking that this member
  exists. A user-defined space declaring `linear_element_indexing =
  false`, and its `SharedSpace`, no longer satisfy this concept, nor
  `LinearFunctionalSpaceConcept` unless they satisfy
  `LinearQuadratureSpaceConcept`: `Function`, `FunctionView` and the
  algorithms reject them at compile time. The spaces provided by `MGIS`
  are not affected.
- The sizes and offsets of the variables whose type is the derivative of
  a tensorial type alias of `MFront` (such as `StressStensor`, `Stensor`,
  `TVector` or `Tensor`) with respect to a non-scalar type, for instance
  `derivative_type<StressStensor, StrainStensor>`, are only right for
  behaviours generated by `TFEL` Version 5.2. Former versions of `TFEL`
  export a type identifier that `MGIS` decodes as another type (`76`,
  i.e. `derivative_type<stensor<1, real>, real>`, for
  `derivative_type<StressStensor, StrainStensor>`): `MGIS` then
  allocates too few values for such a variable and the behaviour reads
  and writes past the storage of each integration point. Those
  behaviours must be generated again with `TFEL` Version 5.2. The
  identifiers of all other variables are unchanged.
- The `load` function of `MGIS/MaterialProperty` refuses the material
  properties generated by other interfaces of `MFront` than `generic`
  and `generic-parallel`. Their functions were called with the prototype
  of the `generic` interface, which is not theirs. For the `cyrano`
  interface, whose output status has 64-bit integers on 64-bit systems,
  the values were right but the errors were wrongly reported, and their
  messages were written past the end of the output status.

## New definitions of the field holders of the `MaterialStateManager` class

In Version 3.1, `MaterialStateManager::FieldHolder` was an alias to
`std::variant<real, std::span<real>, std::vector<real>>`, the material
properties and the external state variables were stored in
`std::map<std::string, FieldHolder>` and the mass density in a
`std::optional<FieldHolder>`.

In Version 3.2:

- `MaterialStateManager::MutableFieldHolder` is a structure whose member
  `value` is a `std::variant<real, std::span<real>, std::vector<real>>`,
  i.e. the former `FieldHolder`, and whose member `shall_be_updated`
  states if the values are updated by the `update` and `revert`
  functions.
- `MaterialStateManager::FieldHolder` is a structure derived from
  `std::variant<std::monostate, std::span<const real>,
  MutableFieldHolder>`. The `std::span<const real>` alternative refers
  to immutable externally allocated memory.
- The members `material_properties` and `external_state_variables` are
  of type `std::map<std::string, FieldHolder, std::less<>>`. The
  transparent comparator `std::less<>` allows looking up a variable
  using a `std::string_view`.
- The member `mass_density` is of type
  `std::optional<MutableFieldHolder>`.

The following code, valid in Version 3.1:

~~~~{.cxx}
const auto& h = s.material_properties.at("YoungModulus");
if (std::holds_alternative<real>(h)) {
  const auto E = std::get<real>(h);
}
const auto rho = std::get<real>(*(s.mass_density));
~~~~

shall be written as follows in Version 3.2:

~~~~{.cxx}
using MutableFieldHolder = MaterialStateManager::MutableFieldHolder;
const auto& h = s.material_properties.at("YoungModulus");
if (std::holds_alternative<MutableFieldHolder>(h)) {
  const auto& v = std::get<MutableFieldHolder>(h).value;
  if (std::holds_alternative<real>(v)) {
    const auto E = std::get<real>(v);
  }
}
const auto rho = std::get<real>(s.mass_density->value);
~~~~

Code naming the former type of the maps, for instance
`const std::map<std::string, MaterialStateManager::FieldHolder>&`, shall
use the new comparator or `auto`.

## Views of `MGIS/Function` named after the way they access the memory

The views of `MGIS/Function` whose components are not interleaved were
named after an expected effect, the coalescence of the memory accesses
on GPUs. Whether the memory accesses are coalesced depends on the layout
of the data and on the mapping of the threads to the data, not on the
views. Like the views of `TFEL/Math` that they return (`CoalescedView`
and `StridedCoalescedView`, renamed `ScatteredView` and `StridedView` in
`TFEL` Version 5.2), those views are now named after the way they access
the memory:

- a scattered memory access uses one memory location per component,
- a strided memory access uses the memory location of the first
  component and the stride between two successive components.

The classes of Version 3.1 are renamed as follows:

- `CoalescedMemoryAccessFunctionViewBase` is renamed
  `ScatteredMemoryAccessFunctionViewBase`,
- `CoalescedMemoryAccessTensorView` is renamed
  `ScatteredMemoryAccessTensorView`,
- `CoalescedMemoryAccessCompositeTensorsView` is renamed
  `ScatteredMemoryAccessCompositeTensorsView`.

The former names are deprecated aliases of the new ones: code using them
still compiles and behaves the same, but the compilers report their
usage. The same holds for the
`CoalescedMemoryAccessCompositeTensorsViewMutableValue` and
`CoalescedMemoryAccessCompositeTensorsViewConstValue` traits, introduced
in Version 3.1.1. As they are aliases, the former names can not be
forward declared nor specialised.

The `is_mutable` template parameter of the
`CoalescedMemoryAccessFunctionViewBase` alias is `true` by default, as
in Version 3.1.0, so that
`CoalescedMemoryAccessFunctionViewBase<Space, N>` is valid. The
`ScatteredMemoryAccessFunctionViewBase` class has no such default value,
which `nvcc` does not support (see Issue 207): its three template
arguments must be given.

The classes using a strided memory access, introduced during the
development of Version 3.2, were first named
`StridedCoalescedMemoryAccessFunctionViewBase`,
`StridedCoalescedMemoryAccessTensorView` and
`StridedCoalescedMemoryAccessCompositeTensorsView`. Those names, and the
`StridedCoalescedMemoryAccessCompositeTensorsViewMutableValue` and
`StridedCoalescedMemoryAccessCompositeTensorsViewConstValue` traits, are
also deprecated aliases of the new ones
(`StridedMemoryAccessFunctionViewBase`, `StridedMemoryAccessTensorView`,
`StridedMemoryAccessCompositeTensorsView`, etc.), although they were
never part of a release: other projects already build against the
development version.

The headers declaring those classes under their former paths are
deprecated (see below). The former names will be removed in Version 4.0.

## Deprecated headers of `MGIS/Function`

The headers of `MGIS/Function` depending on `TFEL` are located in the
`MGIS/Function/TFEL` directory, and the headers of the views described
above bear the new names of their classes. The headers of Version 3.1
are deprecated: each of them includes the header replacing it and emits
a message at compile-time. They will be removed in Version 4.0.

- `MGIS/Function/Tensors.hxx`, `MGIS/Function/Mechanics.hxx` and
  `MGIS/Function/TensorialFunction.hxx` are replaced by the headers of
  the same name in the `MGIS/Function/TFEL` directory.
- `TensorConcept.hxx`, `TensorView.hxx` and `TensorModifier.hxx`, in the
  `MGIS/Function/Tensors` directory, are replaced by the headers of the
  same name in the `MGIS/Function/TFEL` directory.
- `MGIS/Function/Tensors/CoalescedMemoryAccessTensorView.hxx` and
  `MGIS/Function/Tensors/CoalescedMemoryAccessCompositeTensorsView.hxx`
  are replaced by
  `MGIS/Function/TFEL/ScatteredMemoryAccessTensorView.hxx` and
  `MGIS/Function/TFEL/ScatteredMemoryAccessCompositeTensorsView.hxx`.
- `MGIS/Function/CoalescedMemoryAccessFunctionViewBase.hxx` is replaced
  by `MGIS/Function/ScatteredMemoryAccessFunctionViewBase.hxx`.

The same holds for the headers which were named after the former names
of the views during the development of Version 3.2:

- `MGIS/Function/StridedCoalescedMemoryAccessFunctionViewBase.hxx` is
  replaced by `MGIS/Function/StridedMemoryAccessFunctionViewBase.hxx`.
- In the `MGIS/Function/TFEL` directory,
  `CoalescedMemoryAccessTensorView.hxx` and
  `CoalescedMemoryAccessCompositeTensorsView.hxx` are replaced by
  `ScatteredMemoryAccessTensorView.hxx` and
  `ScatteredMemoryAccessCompositeTensorsView.hxx`.
- In the same directory, `StridedCoalescedMemoryAccessTensorView.hxx`
  and `StridedCoalescedMemoryAccessCompositeTensorsView.hxx` are
  replaced by `StridedMemoryAccessTensorView.hxx` and
  `StridedMemoryAccessCompositeTensorsView.hxx`.

# Documentation

## New `cmake` options

### Support for `CUDA` in `MGIS/Function`

Support for `CUDA` in `MGIS/Function` is enable by
`enable-cuda-algorithms`.

### HDF5 support

The following options control the support of the `HDF5` library:

- `enable-hdf5-support`: enable HDF5 support for save/restore
  operations. Note that if this support is not explicitely requested,
  `MGIS` still tries by default to support `HDF5` but configuration will
  not fail if the `HDF5` library is not found. See
  `enable-hdf5-automatic-support` for details.
- `enable-hdf5-automatic-support`: if set, `MGIS` tries by default to
  support `HDF5` even if enable-hdf5-support` is not set.

### Sanitizers

The `enable-sanitize-options` option takes the list of the sanitizers
to enable, as in `TFEL`. Each sanitizer can also be enabled by its
dedicated option `enable-<name>-sanitizer`. See the [installation
documentation](install.html#sanitizers-and-hardening-options) for
details.

The `Run sanitizers` workflow, launched manually from the `Actions` tab
of the repository, builds `MGIS` with the sanitizers and runs the tests.

## `Doxygen` documentation

The doxygen documentation is now online:
<https://thelfer.github.io/mgis/doxygen/index.html>.

# New features

## Scripts to define environment variables for `MGIS` to work properly

Depending on the system and compilation options, some of following
variables shall be set for `MGIS` to work properly: `MGISHOME`, `PATH`,
`LD_LIBRARY_PATH` and `PYTHONPATH`.

`MGIS` now installs automatically the following files in the installation
directory (refered to `<install_prefix>` in the following):

- `<install_prefix>/share/mgis/env/env.sh` for `UNIX` systems and the
  `bash` and `zsh` shells. This file shall be used as follows:

  ~~~~{.sh}
  $ source <install_prefix>/share/mgis/env/env.sh
  ~~~~
- `<install_prefix>\share\mgis\env\env.ps1` for `PowerShell`
  shell under `Windows`. This file shall be used as follows:

  ~~~~{.sh}
  $ .\<install_prefix>\share\mgis\env\env.ps1
  ~~~~
- `<install_prefix>\share\mgis\env\env.bat` for the historical `cmd`
  shell under `Windows`. This file shall be used as follows:

  ~~~~{.sh}
  $ call <install_prefix>\share\mgis\env\env.bat
  ~~~~

> **Note**
>
> Those variables are not required if `MGIS` is installed
> system-wide (for instance in `/usr/local`) and that the `MGIS`'s
> binaries are not relocated (i.e. moved to a different directory than
> the one specified during the compilation process as the installation
> directory).

> **Note**
>
> If `MGIS` is built with `TFEL` support, the `TFEL` environment
> shall be properly set.

## Profiling

The `Context` class can now measure the time spent in the sections of
code instrumented by the `CatchTimeSection` macro, declared in the
`MGIS/Profiling.hxx` header. Profiling is disabled by default and is
enabled by the `enableProfiling` method. The measured times are stored
in a tree of `ProfilingData` objects whose root is returned by the
`getProfilingResultTree` method.

See the [profiling page](profiling.html) for details.

### Example of usage

~~~~{.cxx}
auto ctx = Context{};
ctx.enableProfiling(true);
{
  CatchTimeSection(ctx, "IntegrationStep");
  // ... code to be profiled ...
}
const auto& root = ctx.getProfilingResultTree();
~~~~

## The `mgis::terminate` and `mgis::abort` functions

The `mgis::terminate` function, declared in the `MGIS/Config.hxx`
header, terminates the program after calling the terminate handler of
`MGIS` with the given message. The default terminate handler prints the
message on the standard error stream and calls `std::terminate`. The
`mgis::abort` function is an alias to `mgis::terminate`.

The `terminate` methods of the `Context` class call `mgis::terminate`
with the error messages registered in the context.

### Example of usage

~~~~{.cxx}
if (!isInvariantSatisfied) {
  mgis::terminate("internal error: invariant not satisfied");
}
~~~~

# New features of the `MGIS/Behaviour` library

## Save/restore operations in `MaterialStateManager` and `MaterialDataManager`

If `HDF5` support is enabled, two functions `save` and `restore` are
available:

- The `save` function allows saving the values stored in a
  `MaterialStateManager` or in a `MaterialDataManager` to an `HDF5`
  file.
- The `restore` function allows retrieving the values stored in a
  `MaterialStateManager` or in a `MaterialDataManager` from an `HDF5`
  file.

Those functions have options allowing to precisely select what is saved
or restored.

By default, one expects to restore the maximum amount of information.
The `getGreedyMaterialStateManagerRestoreOptions` function creates
option that can restore everything that has been saved.

## Control on variables updated/reverted in `MaterialStateManager`

By default, material properties, mass density and external state
variables are updated by the `update` and `revert` functions.

This can now be controlled by passing a value of the
`MaterialStateManager::UpdatePolicy` type to the functions
`setMaterialProperty`, `setMassDensity` or `setExternalStateVariable`.

### Example of usage

~~~~{.cxx}
setExternalStateVariable(m.s1, "Temperature", T1,
                         MaterialStateManager::UPDATE);
~~~~

## Initialize functions and post-processings in the `C` and `fortran` bindings

### `C` bindings

The initialize functions of a behaviour are described by
`mgis_bv_behaviour_get_number_of_initialize_functions`,
`mgis_bv_behaviour_get_initialize_function_name`,
`mgis_bv_behaviour_get_initialize_function_inputs_size`,
`mgis_bv_behaviour_get_number_of_initialize_function_inputs`,
`mgis_bv_behaviour_get_initialize_function_input_name`,
`mgis_bv_behaviour_get_initialize_function_input_type` and
`mgis_bv_behaviour_get_initialize_function_input_offset`, and executed
by `mgis_bv_execute_initialize_function` (behaviour data view),
`mgis_bv_execute_initialize_function_2` (behaviour data),
`mgis_bv_execute_initialize_function_material_data_manager` (all
integration points, using a thread pool) and
`mgis_bv_execute_initialize_function_material_data_manager_part` (range
of integration points). The inputs are passed as an array and its size.

The post-processings are described by
`mgis_bv_behaviour_get_number_of_post_processings`,
`mgis_bv_behaviour_get_post_processing_name`,
`mgis_bv_behaviour_get_post_processing_outputs_size`,
`mgis_bv_behaviour_get_number_of_post_processing_outputs`,
`mgis_bv_behaviour_get_post_processing_output_name`,
`mgis_bv_behaviour_get_post_processing_output_type` and
`mgis_bv_behaviour_get_post_processing_output_offset`, and executed by
`mgis_bv_execute_post_processing`, `mgis_bv_execute_post_processing_2`,
`mgis_bv_execute_post_processing_material_data_manager` and
`mgis_bv_execute_post_processing_material_data_manager_part`. The
outputs are passed as an array and its size.

### `fortran` bindings

The `mgis_behaviour` module now exposes the corresponding functions for
the initialize functions: `behaviour_get_number_of_initialize_functions`,
`behaviour_get_initialize_function_name`,
`behaviour_get_initialize_function_inputs_size`,
`behaviour_get_number_of_initialize_function_inputs`,
`behaviour_get_initialize_function_input_name`,
`behaviour_get_initialize_function_input_type`,
`behaviour_get_initialize_function_input_offset`,
`execute_initialize_function` (behaviour data),
`execute_initialize_function_material_data_manager` and
`execute_initialize_function_material_data_manager_part`, and for the
post-processings: `behaviour_get_number_of_post_processings`,
`behaviour_get_post_processing_name`,
`behaviour_get_post_processing_outputs_size`,
`behaviour_get_number_of_post_processing_outputs`,
`behaviour_get_post_processing_output_name`,
`behaviour_get_post_processing_output_type`,
`behaviour_get_post_processing_output_offset`,
`execute_post_processing` (behaviour data),
`execute_post_processing_material_data_manager` and
`execute_post_processing_material_data_manager_part`. As in the other
functions of this module, indices, offsets and ranges of integration
points start at 1.

## Time step scaling factor proposed by the behaviours in the `C` and `fortran` bindings

The integrations of a material data manager in the `C` bindings only
returned the exit status, whereas the `C++` functions also return the
time step scaling factor proposed by the behaviour. The following
functions also return this factor, i.e. the minimum of the factors
proposed at the integration points, which is also meaningful if the
integration failed:

- `mgis_bv_integrate_material_data_manager_with_options_2` and
  `mgis_bv_integrate_debug_material_data_manager_with_options_2` (all
  the integration points, using a thread pool);
- `mgis_bv_integrate_material_data_manager_part_2` and
  `mgis_bv_integrate_debug_material_data_manager_part_2` (range of
  integration points).

They take the arguments of the functions without the `_2` suffix, with
an additional output after the exit status. The `mgis_behaviour` module
of the `fortran` bindings exposes them as
`integrate_material_data_manager_with_options_2`,
`integrate_debug_material_data_manager_with_options_2`,
`integrate_material_data_manager_part_2` and
`integrate_debug_material_data_manager_part_2`.

# New features of the `MGIS/MaterialProperty` library

## Material properties generated by the `generic-parallel` interface

The `generic-parallel` interface of `MFront` (`TFEL` 5.2 or later)
generates functions evaluating a material property on a batch of points,
on CPUs or on GPUs. The `load` function recognizes those libraries by the
version of their functions (`<name>_generic_parallel_api_version`
symbol) and fills the new members of the `MaterialProperty` structure:

- `mfront_interface`: interface of `MFront` used to generate the
  material property;
- `batch_api_version`: version of the functions of batches of points;
- `backend`: backend of the library (for instance `cuda`, `hip`, `stlpar`,
  `sycl`, `arcane` or `kokkos`);
- `memory_space`: memory space of the computations (`host`, `device` or
  `any`);
- `execution_policy`: identifier of the execution policy expected by the
  library;
- `batch_fct` and `batch_report_fct`: functions evaluating the material
  property on a batch of points and analysing the statistics of an
  evaluation.

A library exporting another version of those functions, an invalid memory
space, or generated by a version of the `generic-parallel` interface which
does not export the version of its functions, is refused. The
`isGenericParallelMaterialProperty` function tells if a material property
provides the functions of batches of points.

In the `python` bindings, the `MaterialProperty` class exposes
`mfront_interface`, `batch_api_version`, `backend`, `memory_space` and
`execution_policy`, and `isGenericParallelMaterialProperty` is available.

The types of those functions (`mgis_mp_BatchData`,
`mgis_mp_BatchStatistics`, `mgis_mp_BatchOutputStatus`,
`mgis_gp_atomic_size_type`, etc.), declared in
`MGIS/MaterialProperty/BatchMaterialPropertyFctPtr.hxx`, are copies of the
ones of `TFEL`: `MGIS` does not depend on `TFEL`. The execution policies of
the backends are defined by `TFEL`: `MGIS` only declares their type
(`MGIS/BackendExecutionPolicy.h`), and a code creating a policy includes the
headers of `TFEL` and links the `MFrontGenericParallelRuntime` library.

### Example of usage

~~~~{.cxx}
using namespace mgis::material_property;
const auto mp = load("libGenericParallelMaterial-stlpar.so", "YoungModulus");
const auto T = std::array<mgis::real, 4u>{300, 400, 500, 600};
auto E = std::array<mgis::real, 4u>{};
const auto args = std::array<BatchConstField, 1u>{
    BatchConstField{.values = T.data(), .point_stride = 1}};
const auto d = BatchData{.number_of_points = 4,
                         .output = BatchField{.values = E.data(), .point_stride = 1},
                         .arguments = args.data(),
                         .number_of_arguments = 1,
                         .out_of_bounds_policy = MGIS_MATERIALPROPERTY_NONE_POLICY,
                         .statuses = nullptr,
                         .statistics = nullptr,
                         .execution_policy = nullptr};
auto s = BatchOutputStatus{};
const auto r = mp.batch_fct(&s, &d);
~~~~

# New features of the `MGIS/Function` library

## Support for quantities

Quantities is features of the [TFEL/Math
library](https://thelfer.github.io/tfel/web/tfel-math.html#sec:tfel_math:quantities)
which allows assigning an unit to a floating point number.

`MGIS/Function` provides `as_qt` to turn a function into a view
returning quantities. Tensor modifiers, such as `as_stensor` now allows
to specify a quantity as an optional argument.

### Example of usage

~~~~{.c++}
// make a view of a scalar function which returns a stress value
auto s = f | as_qt<stress>;
// make a view of the function return a symmetric tensor in 2D whose values are stress
auto s = f2 | as_stensor<2u, stress>;
~~~~

## Functions using a strided memory access

The following classes have been introduced:

- `StridedMemoryAccessTensorView`
- `StridedMemoryAccessCompositeTensorsView`

Those classes access the components of a function through the memory
location of the first one and the stride between two successive
components, which is the size of the space.

### `StridedMemoryAccessTensorView`

`StridedMemoryAccessTensorView` is a tensorial function view which
stores its components in non interleaved manner using the following
scheme:

~~~~
| <------- Component 1 ---------> |....| <----- Component Nc ---------> |
+-------++-------++------++-------+----+-------++------++------++-------+
| Elt 1 || Elt 2 || .... || Elt N |....| Elt 1 ||Elt 2 || .... || Elt N |
+-------++-------++------++-------+----+-------++------++------++-------+
~~~~

#### Example of usage

~~~~{.cxx}
constexpr auto ne = size_type{2};
auto space = BasicLinearSpace{ne};
std::array<const real, 4 * ne> values = {1, 10, 2, 20, 3, 30, 4, 40};
const auto f = StridedMemoryAccessTensorView<
    BasicLinearSpace, tfel::math::stensor<2, real>, false>{space, values};
const auto e1 = f(0);
// e1 = {1, 2, 3, 4}
const auto e2 = f(1);
// e2 = {10, 20, 30, 40}
~~~~

### `StridedMemoryAccessCompositeTensorsView`

`StridedMemoryAccessCompositeTensorsView` allows retrieving scalar or
tensorial objects which are stored in a non interleaved manner.

#### Example of usage

~~~~{.cxx}
using CompositeFunctionView =
    StridedMemoryAccessCompositeTensorsView<BasicLinearSpace, 4, false>;
constexpr auto ne = size_type{2};
auto space = BasicLinearSpace{ne};
std::array<const real, 4 * ne> values = {1, 10, 2, 20, 3, 30, 4, 40};
const auto f = CompositeFunctionView{space, values};
const auto e1 = f.get<0, tfel::math::stensor<2, real>>(0);
// e1 = {1, 2, 3, 4}
const auto e2 = f.get<0, tfel::math::stensor<2, real>>(1);
// e2 = {10, 20, 30, 40}
~~~~

## Allow modifiers to handle temporary views

In Version 3.1, passing a temporary view to a modifier would create an
evaluator. This behaviour was due to the fact that:

- modifier could not operate on temporary functions (i.e. could not
  operator on an `rvalue` in `C++`'s precise wording)
- immutable views generally also matches the `EvaluatorConcept`, and
  modifiers were authorized to operate on temporary evaluators

In Version 3.2, modifiers are now allowed to operate on temporary views.
This following code now generates a view rather than an evaluator:

~~~~{.cxx}
// creating an array view from an rvalue.
auto v = f.view() | as_array<2>;
~~~~

> By comparison, to achieve the same behaviour in Version 3.1, creation of
> an intermediate variable was required, as follows:
> 
> ~~~~{.cxx}
> // creating an array view in Version 3.1:
> auto f_view = f.view();
> auto v = f_view | as_array<2>;
> ~~~~

## Temporary views can be used in "assignement" `operator|` and `assign` function

In Version 3.1, "assignement" `operator|` and `assign` function did not
accept temporaries.

This behaviour has been changed in Version 3.2 which allows a more
direct code:

~~~~{.cxx}
f2 | as_scalar | (f | as_scalar); // "assignement" operator|
~~~~

or equivalently:

~~~~{.cxx}
assign(ctx, f | as_scalar, f2 | as_scalar);
~~~~

> By comparison, Version 3.1 would have forced to store the view resulting
> from `f | as_scalar` into a temporary as follows:
> 
> ~~~~{.cxx}
> auto tmp = f | as_scalar;
> assign(ctx, tmp, f2 | as_scalar);
> ~~~~

# Issues fixed

## Issue 460: Build system and installation: defects with zsh, Ninja Multi-Config and several installations of TFEL

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/460>

## Issue 459: Installation and packaging: environment scripts with MGIS_SUFFIX, website without pages, CPack components, installation page

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/459>

## Issue 455: Crash at exit when a behaviour library is the only user of a threaded runtime (libgomp)

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/455>

## Issue 444: Python bindings: new review

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/444>

## Issue 430: Material properties generated by another interface than generic are loaded and called with the wrong prototype

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/430>
  
## Issue 425: Python bindings on Windows: DLL directory of MGIS

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/425>

## Issue 419: With MGIS_APPEND_SUFFIX the libraries, headers and Fortran modules keep their names, so suffixed installations in one prefix still overwrite each other

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/419>

## Issue 415: Second review of 3.2: documentation, demos and tests

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/415>

## Issue 413: Second review of 3.2: defects of the state managers, HDF5, MGIS/Function, Python bindings and build system

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/413>

## Issue 412: Build system: enable-sanitize-options does not enable AddressSanitizer

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/412>

## Issue 410: C and Fortran bindings: error message of the behaviour lost by the initialize functions, post-processings and integrations, and tests of #398 on uniform values

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/410>

## Issue 408: C and Fortran bindings: the time step increase factor proposed by the behaviours is not returned by the integrations of a material data manager

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/408>

## Issue 406: Fixes of the 3.2 review: incomplete fixes and regressions in merged code

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/406>

## Issue 403: Rotation matrices: documentation describing the transpose of the matrix of MTest, rotate and rotate_backwards undocumented, frames inverted in a test comment

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/403>

## Issue 395: FEniCS bindings: build with the legacy DOLFIN 2019.2 of current distributions (C++ standard, ufl_legacy)

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/395>

## Issue 393: Installed libraries without RUNPATH, and empty entries added by the installed environment scripts

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/393>

## Issue 387: Documentation and metadata for 3.2: release notes, link with TFEL and licences, Doxygen version, codemeta.json, version tables

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/387>

## Issue 385: Defects found while fixing the review: test leak, addTask with arguments, unallocated tangent operator, CUDA workflow option, test environment order, Fortran test summary

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/385>

## Issue 383: MGIS/Function: fixed data layouts whose size exceeds the stride, and the value of linear_element_indexing, are not checked

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/383>

## Issue 382: CMake packages installed in share/mgis/cmake, where find_package does not look

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/382>

## Issue 381: Python bindings: MaterialProperty exposes neither the unit system nor the generic-parallel description

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/381>

## Issue 380: FEniCS tests do not compile and pass with a zero solution

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/380>

## Issue 374: [ci] Add proper support for sanitizers

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/374>

## Issue 373: [ci] Add debug build in the test matrix

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/373>

## Issue 370: CMake packages: environment variables, version files, static library options, suffixed modules and multi-configuration tests

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/370>

## Issue 368: Build system: Doxygen install, minimum CMake version, sanitizer options, installation of the FEniCS bindings

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/368>

## Issue 366: Tests: C external state variables, rotations, mechanical evaluators and FunctionTest::test14 cannot detect the defects they test

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/366>

## Issue 362: Managers: rdt of MaterialDataManager never used, C functions declared without definition, uniform material property from C, initializer and integrate_debug documentation

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/362>

## Issue 358: FEniCS: rotations in place, failed integrations assembled, axisymmetric temperature gradient, unchecked hypotheses and strides

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/358>

## Issue 356: Fortran bindings: tangent operators made of several blocks, access to the tangent operator array of a behaviour data, external state variables set by name

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/356>

## Issue 354: MGIS/Function: free check of TensorModifier, const getNumberOfComponents, view of a const TensorialFunction

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/354>

## Issue 352: Python bindings: loadFromDatabase with finite strain options, integration options and speed of sound, State setters by offset, output arrays converted to copies

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/352>

## Issue 348: Thread pool with zero threads, addTask lifetime, ThreadedTaskResult copies, failure handlers returning references, fatal failure handler and error messages

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/348>

## Issue 346: Finite strain conversions accepting other stress measures, uniformity of external state variables stored as arrays, trailing blanks of Fortran strings

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/346>

## Issue 344: Documentation pages with wrong types, names and examples, and test slips leaving values unchecked

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/344>

## Issue 342: MGIS/Function with TFEL: logarithmic strain, TensorialFunction copies, QuantityModifier check, finite strain stiffness conversion and MutableScalarConcept

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/342>

## Issue 340: Build system: headers and CMake packages of the installation, environment scripts, Debug flags and test targets

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/340>

## Issue 338: MGIS/Function: CUDA assign leaves multi-component values unassigned, parallel overloads depend on the include order, and other defects of the algorithms

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/338>

## Issue 336: C bindings: null arguments and offsets out of range, headers not usable from C, DTAU_DDF and fixed-dimension types refused, messages and documentation

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/336>

## Issue 334: States: mass density lost by update and revert, rejected external storage, print_markdown bound check, integrate_debug report names

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/334>

## Issue 332: MGIS/Function: accessors, layout constructors, checkCompatibility and view<N> of FunctionView, coalesced views and binary_operation

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/332>

## Issue 330: Loading of behaviours and models: error messages, eto-pk1 kinematic, documentation, exported and installed symbols

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/330>

## Issue 328: Fortran bindings: status of the free functions, debug output, modules not installed and integration tests checking the first point twice

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/328>

## Issue 326: Debug builds with gcc fail, and the MGIS_TRY macros and the const operators of ThreadedTaskResult do not compile

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/326>

## Issue 324: HDF5 save/restore: mass density option, externally stored scalars, behaviours without internal state variables, rank checks and absolute paths

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/324>

## Issue 322: Python bindings: shape of BehaviourData.K, update policy of setMaterialProperty and other defects

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/322>

## Issue 320: generic-parallel material properties: the libraries generated by TFEL 5.2 can't be loaded nor checked

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/320>

## Issue 308: Wrong statements and typos in the documentation and error messages

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/308>

## Issue 307: `getVariableOffset` terminates the program, thread pool tasks outlive an exception

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/307>

## Issue 306: Python bindings: strided NumPy arrays read as contiguous, initializers without constructor

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/306>

## Issue 305: Initialize functions and post-processings do not receive the behaviour options

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/305>

## Issue 304: Copies of rotation matrices point into the storage of the original

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/304>

## Issue 297: The fatal failure handler raises instead of aborting for non optional values

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/297>

## Issue 296: Rotation matrix storage order documented backwards

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/296>

## Issue 295: FEniCS binding mixes up the jacobian stride in two dimensions

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/295>

## Issue 293: Python constructors do not keep the referenced behaviour alive

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/293>

## Issue 292: Variable lookup returns a reference into a temporary vector

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/292>

## Issue 290: NumPy arrays are exposed as non-owning views with no lifetime link

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/290>

## Issue 289: Quantity modifier keeps a reference into a temporary

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/289>

## Issue 288: Tensor views over function views are never size-checked

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/288>

## Issue 286: Scalar reductions return zero instead of failing

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/286>

## Issue 285: Fixed-size views alias temporaries returned by value

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/285>

## Issue 284: `FixedSizeModifier` breaks the check chain

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/284>

## Issue 283: With the exception policy enabled, every error terminates the process

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/283>

## Issue 282: Restoring a non-scalar per-point field overflows the buffer

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/282>

## Issue 281: Restoring a per-point scalar field into a uniform holder reads nothing

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/281>

## Issue 280: Restoring from HDF5 never creates a missing field

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/280>

## Issue 279: Saving a material data manager to HDF5 always fails

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/279>

## Issue 278: Speed of sound computed from a zero mass density

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/278>

## Issue 277: Initialize functions and post-processings report success after failing

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/277>

## Issue 275: Material axis size checks are inverted

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/275>

## Issue 274: Kirchhoff stress block declared as a non-symmetric tensor

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/274>

## Issue 273: Fortran tangent operator view is transposed only for square blocks

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/273>

## Issue 272: Fortran upper bound accessor compares against an undefined variable

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/272>

## Issue 271: C rotation functions call null pointers on isotropic behaviours

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/271>

## Issue 270: Fortran tangent operator accessor builds its shape from an unset variable

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/270>

## Issue 269: Fortran internal state variable accessor uses the variable count as the array size

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/269>

## Issue 268: Fortran array rotation functions pass the point count by reference

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/268>

## Issue 267: Fortran rotation interfaces pass array descriptors instead of addresses

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/267>

## Issue 266: Hydrostatic pressure function returns the von Mises stress

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/266>

## Issue 265: `integrate_debug` crashes from the second integration point

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/265>

## Issue 264: Update policy test inverted for non-uniform external storage

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/264>

## Issue 261: [[error-handling]] add proper `abort` and `terminate` functions

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/261>

## Issue 258: `construct` does not work for objects non movable and non copyable

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/258>

## Issue 257: Conversion of `InvalidResult` to optional type may be ambiguous if InvalidType is convertible to the type hold by the `optional`

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/257>

## Issue 255: Fix `InvokeTest` on `MacOS`

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/255>

## Issue 250: Add `ErrorBacktrace::assertOrTerminate` 

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/250>

## Issue 248: Add `ErrorBacktrace::terminate` 

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/248>

## Issue 245: Add an overload of `isInvalid` for taking an `InvalidResult` as argument

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/245>

## Issue 244: Avoid repeating `Context` object in `construct`, `make_unique` or `make_shared` (and siblings) when the constructor takes a `Context` as first argument`

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/244>

## Issue 236: [mgis-function] Allow "assignement" operator | and `assign` algorithm to work on temporary views

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/236>

## Issue 235: warning: `__COUNTER__` is a C2y extension [-Wc2y-extensions]

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/235>

## Issue #233: [cmake] Add a build-tests target

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/233>

## Issue 232: [mgis-function] add more constraint on the `assign` algorithm to detect if values of the function can be assigned to the values of the evaluator

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/232>

## Issue 227: [mgis-function] allow modifiers and views to take lightweigh functions views by copy, i.e. alleviate restrictions that views and modifiers can't operate on temporaries

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/227>

## Issue 226: [mgis-function] make assign_value extensible to support external types

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/226>

## Issue 224: [github-actions] Add support actions based on `Mac Os`, `Windows/Visual Studio` and `Windows/MingGW`

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/224>

## Issue 220: [mgis-function] Add support for `nvcc`

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/220>

## Issue 219: Enable profiling via Context

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/219>

## Issue 210: [documentation] Deployment of the doxygen documentation

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/210>

## Issue 209: Add basic support for `save`/`restore` operations in  `MaterialDataManager`

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/209>

## Issue 202: Add the ability to update only the state variables of a `MaterialStateManager`

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/202>

## Issue 200: Create environment file in the installation directory

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/200>

## Issue 199: [mgis-function] add support for `TFEL/Math`'s quantities

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/199>

## Issue 196: [MGIS/Function] Add function view with strided coalesent memory access

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/196>

## Issue 195: [python] Expose `setMaterialProperty`

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/195>

## Issue 191: Document error handling

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/191>

## Issue 160: Add pre-compiled postprocessings based on `MGIS/Function`

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/160>

## Issue 158: Model implicite for LICOS software

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/158>

## Issue 105: [mgis.fenics] tutorial for small strain and finite strain crystal plasticity

A new demo of the `mgis.fenics` module, contributed by Jean-Michel
Scherer, describes the tension of a polycrystal at small and finite
strains with a crystal viscoplastic behaviour (see the [documented
demo](mgis_fenics_polycrystal.html)). Its sources are distributed in
the `docs/web/demos/mgis_fenics_polycrystal` directory.

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/105>

## Issue 90: [mgis.fenics] Handle integration failure

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/90>

## Issue 89: [fortran bindings] Add support for behaviour initialize functions

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/89>

## Issue 88: [c bindings] Add support for behaviour post-processings

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/88>

## Issue 87: [fortran bindings] Add support for behaviour initialize functions

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/87>

## Issue 86: [c bindings] Add support for behaviour initialize functions

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/86>

## Issue 76: [mgis.fenics] Error in the implementation of the phase-field behaviour

For more details, see <https://github.com/thelfer/MFrontGenericInterfaceSupport/issues/76>

# Acknowledgements

The authors are grateful to the many contributors to the `TFEL/MFront`
project. This research was conducted in the framework of the PLEIADES
project, which was supported financially by the CEA (Commissariat à
l’Énergie Atomique et aux Énergies Alternatives), EDF (Électricité de
France) and Framatome. Work on `MGIS/Function` was performed as part of
the EURATOM OperaHPC Project co-funded by the European Union.
