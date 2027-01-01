cmake_minimum_required(VERSION 3.20)
string(CONCAT MFrontGenericInterfaceSupportDescription
	"The MFrontGenericInterfaceSupport project provides "
	"useful feature for solvers' developpers to "
    "integrate MFront generated material libraries.")

include(cmake/modules/mgis.cmake)
set(MFrontGenericInterfaceSupportDevelopmentVersion ON)
project("mfront-generic-interface"
        VERSION 4.0.0
        DESCRIPTION  "${MFrontGenericInterfaceSupportDescription}"
        HOMEPAGE_URL "https://thelfer.github.io/mgis/web/index.html")

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# rpath of the installed libraries and python modules, so that they find
# the MGIS libraries and their dependencies (TFEL, HDF5) without setting
# LD_LIBRARY_PATH (as TFEL does on macOS). Values given by the user are
# kept. CMAKE_SKIP_INSTALL_RPATH disables it.
if(NOT DEFINED CMAKE_INSTALL_RPATH_USE_LINK_PATH)
  set(CMAKE_INSTALL_RPATH_USE_LINK_PATH TRUE)
endif(NOT DEFINED CMAKE_INSTALL_RPATH_USE_LINK_PATH)
list(FIND CMAKE_PLATFORM_IMPLICIT_LINK_DIRECTORIES
     "${CMAKE_INSTALL_PREFIX}/lib${LIB_SUFFIX}" isSystemDir)
if((NOT DEFINED CMAKE_INSTALL_RPATH) AND ("${isSystemDir}" STREQUAL "-1"))
  set(CMAKE_INSTALL_RPATH "${CMAKE_INSTALL_PREFIX}/lib${LIB_SUFFIX}")
endif()

# component of the files installed without one (libraries, headers,
# cmake packages), on which the bindings depend. It is required in the
# installers, as the default component of cmake is.
set(CMAKE_INSTALL_DEFAULT_COMPONENT_NAME mgis)
set(CPACK_COMPONENT_MGIS_REQUIRED ON)
set(CPACK_COMPONENT_MGIS_DESCRIPTION
  "Contains the MGIS libraries, headers and cmake packages")

# enable tests
option(enable-testing "" ON)

# portable-build
option(enable-portable-build "produce binary that can be shared between various machine (same architecture, same gcc version, different processors" OFF)

# OpenMP
option(enable-openmp "enable openmp" OFF)
if(enable-openmp)
find_package(OpenMP REQUIRED)
endif(enable-openmp)

# enable mgis-function
option(enable-mgis-function "enable mgis function" ON)
option(enable-mgis-function-precompiled-operations
       "enable compilations of some tensorial operations of basic functions. \
        This requires mgis-functions to be handled **and** TFEL support" ON)
# enable exceptions usage
option(enable-exceptions "use exceptions to report contract violation and error reporting" OFF)

# support for STL parallel algorithms
option(enable-parallel-stl-algorithms "enable STL parallel algorithms" ON)

# support for CUDA algorithms
option(enable-cuda-algorithms "enable CUDA parallel algorithms" OFF)

if(enable-cuda-algorithms)
  enable_language(CUDA)
  if(CMAKE_CUDA_COMPILER_ID STREQUAL "NVIDIA")
    set(MGIS_CUDA_FLAGS "--expt-relaxed-constexpr" "--extended-lambda" "--diag-suppress=20012")
  else()
    set(MGIS_CUDA_FLAGS)
  endif(CMAKE_CUDA_COMPILER_ID STREQUAL "NVIDIA")
endif(enable-cuda-algorithms)

# C-bindings (placed before compiler detection)
option(enable-c-bindings "enable c bindings support")

# fortran-bindings (placed before compiler detection)
option(enable-fortran-bindings "enable fortran bindings support" OFF)
if(enable-fortran-bindings)
  if(NOT enable-c-bindings)
    message(FATAL_ERROR "c-bindings must be enabled for fortran bindings.")
  endif(NOT enable-c-bindings)
  enable_language (Fortran)
endif(enable-fortran-bindings)

#python bindings
option(enable-python-bindings "enable  python bindings support" OFF)

if(enable-python-bindings)
  # The legacy Development component is not used: it requires the python
  # library (Python_LIBRARIES), which FindPython does not locate in the
  # isolated cibuildwheel build environment. Development.Module is used
  # instead, and Development.Embed (which requires the library) is optional.
  # The python modules are linked through pybind11::module and do not need
  # the python library. This mirrors the tfel-mfront package.
  find_package(Python REQUIRED COMPONENTS Interpreter Development.Module NumPy
               OPTIONAL_COMPONENTS Development.Embed)
  set(HAVE_PYTHON ON)
  if(Python_LIBRARIES)
    get_filename_component(PYTHON_LIBRARY_PATH ${Python_LIBRARIES} PATH)
    get_filename_component(PYTHON_LIBRARY_FULL ${Python_LIBRARIES} NAME)
    string(REGEX REPLACE "lib(.+)\\.(.+)$" "\\1" PYTHON_LIBRARY ${PYTHON_LIBRARY_FULL})
  endif(Python_LIBRARIES)
  message(STATUS "found python          ${Python_VERSION}")
  message(STATUS "python include path   ${Python_INCLUDE_DIRS}")
  message(STATUS "python libraries path ${PYTHON_LIBRARY_PATH}")
  message(STATUS "python library        ${PYTHON_LIBRARY}")
  message(STATUS "python interpreter    ${Python_EXECUTABLE}")
  message(STATUS "Numpy version         ${Python_NumPy_VERSION}")
  message(STATUS "Numpy header path     ${Python_NumPy_INCLUDE_DIRS}")
  # pybind11
  find_package(pybind11 CONFIG REQUIRED)
  message(STATUS "pybind11 version     ${pybind11_VERSION}")
  message(STATUS "pybind11 directory   ${pybind11_DIR}")
  set(CPACK_COMPONENT_PYTHON_BINDINGS_DESCRIPTION
    "Contains the python bindings for MGIS")
  set(CPACK_COMPONENT_PYTHON_BINDINGS_DEPENDS mgis)
  option(enable-pybind11-stubgen "generates stubs for python extensions" ON)
  if(enable-pybind11-stubgen)
    # The modules are imported to generate their stubs: pybind11-stubgen
    # shall be available for the python interpreter they are built for.
    execute_process(COMMAND "${Python_EXECUTABLE}" -c "import pybind11_stubgen"
      RESULT_VARIABLE pybind11_stubgen_import_status
      OUTPUT_QUIET ERROR_QUIET)
    if(pybind11_stubgen_import_status EQUAL 0)
      set(pybind11_stubgen ON)
      message(STATUS "Found pybind11-stubgen for ${Python_EXECUTABLE}")
    endif()
  endif()
  include(cmake/modules/mgis-python-modules.cmake)
  # store the location of the python modules in the MGIS_PYTHON_MODULES_INSTALL_DIRECTORY variable
  # the variable can be set by the user, for instance to "site-packages" by
  # the pip package, see bindings/python/pip
  if(NOT MGIS_PYTHON_MODULES_INSTALL_DIRECTORY)
    if(MGIS_APPEND_SUFFIX)
      if(WIN32)
        set(MGIS_PYTHON_MODULES_INSTALL_DIRECTORY
            bin/python${Python_VERSION_MAJOR}.${Python_VERSION_MINOR}/site-packages/mgis_${MGIS_SUFFIX_FOR_PYTHON_MODULES})
      else(WIN32)
        set(MGIS_PYTHON_MODULES_INSTALL_DIRECTORY
            "lib${LIB_SUFFIX}/python${Python_VERSION_MAJOR}.${Python_VERSION_MINOR}/site-packages/mgis_${MGIS_SUFFIX_FOR_PYTHON_MODULES}")
      endif(WIN32)
    else(MGIS_APPEND_SUFFIX)
      if(WIN32)
        set(MGIS_PYTHON_MODULES_INSTALL_DIRECTORY
            "bin/python${Python_VERSION_MAJOR}.${Python_VERSION_MINOR}/site-packages/mgis")
      else(WIN32)
        set(MGIS_PYTHON_MODULES_INSTALL_DIRECTORY
            "lib${LIB_SUFFIX}/python${Python_VERSION_MAJOR}.${Python_VERSION_MINOR}/site-packages/mgis")
      endif(WIN32)
    endif(MGIS_APPEND_SUFFIX)
  endif(NOT MGIS_PYTHON_MODULES_INSTALL_DIRECTORY)
endif(enable-python-bindings)

# fenics-bindings (placed before compiler detection)
option(enable-fenics-bindings "enable fenics bindings support" OFF)
if(enable-fenics-bindings)
  # Find DOLFIN. The DOLFIN use file overrides the
  # CMAKE_CXX_STANDARD variable (C++11), so we reset it after
  # including it to the current version
  set(_CMAKE_CXX_STANDARD "${CMAKE_CXX_STANDARD}")
  find_package(DOLFIN REQUIRED)
  include(${DOLFIN_USE_FILE})
  set(CMAKE_CXX_STANDARD "${_CMAKE_CXX_STANDARD}")
endif(enable-fenics-bindings)

# julia-bindings (placed before compiler detection)
option(enable-julia-bindings "enable julia bindings support" OFF)
if(enable-julia-bindings)
  # The current version (0.16.0) of CxxWrap overrides the
  # CMAKE_CXX_STANDARD variables, so we reset it after
  # calling find_package to the current version
  set(_CMAKE_CXX_STANDARD "${CMAKE_CXX_STANDARD}")
  find_package(JlCxx REQUIRED)
  set(CMAKE_CXX_STANDARD "${_CMAKE_CXX_STANDARD}")
  set(CPACK_COMPONENT_JULIA_BINDINGS_DESCRIPTION
    "Contains the julia bindings for MGIS")
  set(CPACK_COMPONENT_JULIA_BINDINGS_DEPENDS mgis)
endif(enable-julia-bindings)

# HDF5 support (optional)

option(enable-hdf5-support "enable HDF5 support" OFF)
option(enable-hdf5-automatic-support "if set, try to support HDF5, even if not explicitly requested by enable-hdf5-support" ON)
if(enable-hdf5-support)
  find_package(HDF5 REQUIRED COMPONENTS CXX)
else(enable-hdf5-support)
  if(enable-hdf5-automatic-support)
    find_package(HDF5 COMPONENTS CXX)
  endif(enable-hdf5-automatic-support)
endif(enable-hdf5-support)
if(HDF5_FOUND)
  set(MGIS_HDF5_SUPPORT ON)
  MESSAGE(STATUS "hdf5 headers     : " ${HDF5_INCLUDE_DIRS})
  MESSAGE(STATUS "hdf5 librairies  : " ${HDF5_LIBRARIES})
  MESSAGE(STATUS "hdf5 definitions : " ${HDF5_DEFINITIONS})
else(HDF5_FOUND)
  set(MGIS_HDF5_SUPPORT OFF)
endif(HDF5_FOUND)

# summary

if(enable-c-bindings)
  message(STATUS "c bindings support enabled")
endif(enable-c-bindings)

if(enable-python-bindings)
  message(STATUS "python bindings support enabled")
endif(enable-python-bindings)

if(enable-fortran-bindings)
  message(STATUS "fortran bindings support enabled")
endif(enable-fortran-bindings)

if(enable-fenics-bindings)
  message(STATUS "FEniCS bindings support enabled")
endif(enable-fenics-bindings)

if(MGIS_HDF5_SUPPORT)
  message(STATUS "HDF5 support enabled")
endif(MGIS_HDF5_SUPPORT)

find_package(Threads)
# if(MINGW)
#   file(WRITE "${CMAKE_BINARY_DIR}${CMAKE_FILES_DIRECTORY}/CMakeTmp/thread-mingw.cxx"
#     "int main(){std::thread t; return 0;}")
#   try_compile(MGIS_MINGW_HAVE_NATIVE_STD_THREAD
#     ${CMAKE_BINARY_DIR}
#     ${CMAKE_BINARY_DIR}${CMAKE_FILES_DIRECTORY}/CMakeTmp/thread-mingw.cxx
#     COMPILE_DEFINITIONS ${COMPILER_CXXFLAGS})
#   if(MGIS_MINGW_HAVE_NATIVE_STD_THREAD)
#     set(MGIS_USE_MINGW_STD_THREADS ON)
#   endif(MGIS_MINGW_HAVE_NATIVE_STD_THREAD)
# endif(MINGW)

# Looking for libdl...
if(UNIX)
  if(NOT MGIS_DL_LIBRARY)
    if((${CMAKE_SYSTEM_NAME} MATCHES "Linux") OR
	(${CMAKE_SYSTEM_NAME} MATCHES "Darwin"))
      find_library(MGIS_DL_LIBRARY
	NAMES dl)
      if(NOT MGIS_DL_LIBRARY)
	MESSAGE(FATAL_ERROR "the libdl library not found. You may want to set the `MGIS_DL_LIBRARY` variable manually")
      endif(NOT MGIS_DL_LIBRARY)
    else((${CMAKE_SYSTEM_NAME} MATCHES "Linux") OR
	(${CMAKE_SYSTEM_NAME} MATCHES "Darwin"))
      set(MGIS_DL_LIBRARY "")
    endif((${CMAKE_SYSTEM_NAME} MATCHES "Linux") OR
      (${CMAKE_SYSTEM_NAME} MATCHES "Darwin"))
  endif(NOT MGIS_DL_LIBRARY)
else(UNIX)
  set(MGIS_DL_LIBRARY "")
endif(UNIX)

#compiler options
include(cmake/modules/compiler.cmake)
if(CMAKE_BUILD_TYPE STREQUAL "Coverage")
  include(cmake/modules/CodeCoverage.cmake)
  SETUP_TARGET_FOR_COVERAGE(coverage ctest coverage)
endif(CMAKE_BUILD_TYPE STREQUAL "Coverage")

#detecting TFEL and MFront
option(disable-tfel "explicitly disable TFEL support. By default, MGIS tries to use TFEL for tests and MGIS/Function" OFF)
option(require-tfel "the configuration fails if TFEL is not found. It is used by the pip package, which requires TFEL with all the features MGIS can use: see bindings/python/pip" OFF)
set(MGIS_REQUIRED_TFEL_VERSION "" CACHE STRING
    "if non-empty, the configuration fails if the version of the TFEL installation is not this one")
if(NOT disable-tfel)
  list(APPEND CMAKE_MODULE_PATH ${CMAKE_CURRENT_SOURCE_DIR}/cmake/modules)
  find_package(TFEL)
  if(TFEL_FOUND)
    include(tfel)
    include(material-properties)
    include(generic-parallel)
    include(behaviours)
  endif(TFEL_FOUND)
endif(NOT disable-tfel)
if(require-tfel)
  if(disable-tfel)
    message(FATAL_ERROR
      "require-tfel and disable-tfel are mutually exclusive")
  endif(disable-tfel)
  if(NOT TFEL_FOUND)
    message(FATAL_ERROR
      "TFEL support is required (require-tfel is ON) but TFEL was not found. "
      "Set TFELHOME or TFEL_DIR to help cmake find it")
  endif(NOT TFEL_FOUND)
  if(NOT MGIS_HAVE_MFRONT_SUPPORT)
    message(FATAL_ERROR
      "TFEL support is required (require-tfel is ON) but the TFEL installation provides no MFront support "
      "(the TFEL libraries TFELMFrontDatabase or MTestFileGenerator were not found)")
  endif(NOT MGIS_HAVE_MFRONT_SUPPORT)
  if(enable-python-bindings AND NOT TFEL_PYTHON_BINDINGS)
    message(FATAL_ERROR
      "the python bindings of MGIS require the python bindings of TFEL "
      "(the mfront.database module), which are not available in this TFEL installation")
  endif(enable-python-bindings AND NOT TFEL_PYTHON_BINDINGS)
  if(MGIS_REQUIRED_TFEL_VERSION AND NOT (TFEL_VERSION STREQUAL MGIS_REQUIRED_TFEL_VERSION))
    message(FATAL_ERROR
      "MGIS_REQUIRED_TFEL_VERSION is '${MGIS_REQUIRED_TFEL_VERSION}' but TFEL version '${TFEL_VERSION}' was found")
  endif(MGIS_REQUIRED_TFEL_VERSION AND NOT (TFEL_VERSION STREQUAL MGIS_REQUIRED_TFEL_VERSION))
endif(require-tfel)

#documentations
option(enable-doxygen-doc "enable generation of the Doxygen documentation" OFF)
option(enable-website "enable generation of the website" ON)

if(enable-doxygen-doc OR enable-website)
  add_custom_target(doc)
endif(enable-doxygen-doc OR enable-website)

# add a target to generate API documentation with Doxygen
if(enable-doxygen-doc)
  file(MAKE_DIRECTORY ${PROJECT_BINARY_DIR}/docs)
  find_package(Doxygen)
  if(DOXYGEN_FOUND)
    configure_file(${CMAKE_CURRENT_SOURCE_DIR}/Doxyfile.in
      ${CMAKE_CURRENT_BINARY_DIR}/Doxyfile)
    add_custom_target(doc-html
      ${DOXYGEN_EXECUTABLE} ${CMAKE_CURRENT_BINARY_DIR}/Doxyfile
      WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
      COMMENT "Generating API documentation with Doxygen" VERBATIM)
    add_dependencies(doc doc-html)
    set(CPACK_COMPONENT_DOXYGEN_DESCRIPTION
      "Contains MGIS' doxygen documentation")
    set(MGIS_GENERATE_DOXYGEN ON)
  else(DOXYGEN_FOUND)
    message(FATAL_ERROR "doxygen is required")
  endif(DOXYGEN_FOUND)
else(enable-doxygen-doc)
  message(STATUS "doxygen documentation is not enabled")
endif(enable-doxygen-doc)

if(enable-website)
  set(MGIS_GENERATE_WEBSITE OFF)
  # Looking for pandoc (http://johnmacfarlane.net/pandoc)
  include(cmake/modules/pandoc.cmake)
  if(MGIS_HAVE_PANDOC)
    set(MGIS_GENERATE_WEBSITE ON)
  endif(MGIS_HAVE_PANDOC)
  if(MGIS_GENERATE_WEBSITE)
    set(CPACK_COMPONENT_WEBSITE_DESCRIPTION
      "Contains the MGIS web site")
  endif(MGIS_GENERATE_WEBSITE)
else(enable-website)
  message(STATUS "Generation of the MGIS website disabled")
endif(enable-website)

add_subdirectory(docs)

if(enable-testing)
  # testing
  set(CTEST_CONFIGURATION_TYPE "${JOB_BUILD_CONFIGURATION}")
  # (must be placed *before* any add_subdirectory, cmake bug ?)
  enable_testing()
  
  if(CMAKE_VERSION VERSION_GREATER 3.21.4)
    set(ctest_args )
    list(APPEND ctest_args --output-junit ctest-results.xml) 
  endif(CMAKE_VERSION VERSION_GREATER 3.21.4)
  add_custom_target(build-tests)
  if(CMAKE_CONFIGURATION_TYPES)
    add_custom_target(check COMMAND
      ${CMAKE_CTEST_COMMAND} ${ctest_args} -T test -C $<CONFIGURATION>
      DEPENDS build-tests)
  else(CMAKE_CONFIGURATION_TYPES)
    add_custom_target(check COMMAND
      ${CMAKE_CTEST_COMMAND} ${ctest_args} -T test
      DEPENDS build-tests)
  endif(CMAKE_CONFIGURATION_TYPES)
endif(enable-testing)

add_subdirectory(include)
add_subdirectory(src)
if(enable-testing)
  add_subdirectory(tests)
endif(enable-testing)
add_subdirectory(bindings)
# shall be included after the other directories
add_subdirectory(env)

# Generation of the stubs of the python modules using pybind11-stubgen.
# This call is placed at the end of the file as it requires that all the
# python modules and all the MGIS libraries have been declared.
if(enable-python-bindings)
  generate_python_stubs()
endif(enable-python-bindings)

# Licences
if(MGIS_APPEND_SUFFIX)
  set(mgis_licences_directory share/doc/mgis-${MGIS_SUFFIX})
else(MGIS_APPEND_SUFFIX)
  set(mgis_licences_directory share/doc/mgis)
endif(MGIS_APPEND_SUFFIX)
install(FILES LICENCE-GNU-LGPL docs/licences/LICENCE-GNU-GPL
  CeCILL-C_V1-en.txt CeCILL-C_V1-fr.txt
  DESTINATION ${mgis_licences_directory})

# Packaging
if(MFrontGenericInterfaceSupportDevelopmentVersion)
  set(CPACK_PACKAGE_VERSION_PATCH "${CMAKE_PROJECT_VERSION_PATCH}-dev")
endif()
set(CPACK_RESOURCE_FILE_LICENSE "${PROJECT_SOURCE_DIR}/LICENCE-GNU-LGPL")
set(CPACK_VERBATIM_VARIABLES YES)
if(NOT CPACK_SOURCE_GENERATOR)
  set(CPACK_SOURCE_GENERATOR "TGZ")
endif(NOT CPACK_SOURCE_GENERATOR)
# the regular expressions are compared with the absolute paths of the files
# of `CMAKE_SOURCE_DIR`, the directory packaged by CPack: the entries of its
# root and of the root of MGIS whose name contains "build" are ignored
string(REGEX REPLACE "([][+.*()^$?|])" "\\\\\\1" MGIS_TOP_SOURCE_DIR_REGEX "${CMAKE_SOURCE_DIR}")
string(REGEX REPLACE "([][+.*()^$?|])" "\\\\\\1" MGIS_SOURCE_DIR_REGEX "${PROJECT_SOURCE_DIR}")
set(CPACK_SOURCE_IGNORE_FILES "^${MGIS_TOP_SOURCE_DIR_REGEX}/[^/]*build"
    "^${MGIS_SOURCE_DIR_REGEX}/[^/]*build" "/\\.git/" "~$")
include(CPack)
