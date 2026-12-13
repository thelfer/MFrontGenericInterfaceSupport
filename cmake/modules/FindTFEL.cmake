# Usage:
#
# # TFELHOME optional for Conan or custom install locations
# set(TFELHOME ${CONAN_TFEL_ROOT})
# find_package(TFEL REQUIRED)
#
# If a suitable environment is found to compile MFront behaviours,
# the following variables are declared:
#   - MGIS_HAVE_MFRONT_SUPPORT
#   - TFEL_INCLUDE_PATH
#   - TFEL_LIBRARIES
#   - TFEL_CXX_STANDARD
#   - TFEL_VERSION
#
# If TFEL libraries are found, the following variable is declared:
#   - MGIS_HAVE_TFEL

set(tfel_libs
    TFELTests
    TFELException
    TFELUtilities
    TFELMaterial
    TFELMath
    MTestFileGenerator
    TFELMFrontDatabase
)

if(DEFINED TFEL_DIR)
  list(APPEND CMAKE_PREFIX_PATH "${TFEL_DIR}")
  # `TFEL_DIR` is the `share/tfel/cmake` directory of the installation
  get_filename_component(TFEL_DIR_PREFIX "${TFEL_DIR}/../../.." ABSOLUTE)
 endif()

if(DEFINED ENV{TFELHOME})
  set(TFELHOME "$ENV{TFELHOME}")
  if(NOT DEFINED TFEL_DIR)
    set(TFEL_DIR "${TFELHOME}/share/tfel/cmake")
    list(APPEND CMAKE_PREFIX_PATH "${TFEL_DIR}")
  endif(NOT DEFINED TFEL_DIR)
  message(STATUS "tfelhome: ${TFELHOME}")
endif()

foreach(tool mfront tfel-check tfel-config mfront-query)
    string(TOUPPER ${tool} toolVar)
    string(REPLACE "-" "_" toolVar ${toolVar})
    # `TFELHOME` and `TFEL_DIR` come before `CMAKE_PREFIX_PATH` and the `PATH`
    find_program(${toolVar} ${tool} HINTS ${TFELHOME} ${TFEL_DIR_PREFIX}
                 PATH_SUFFIXES bin NO_DEFAULT_PATH)
    find_program(${toolVar} ${tool} PATH_SUFFIXES bin)
endforeach()

IF(TFEL_CONFIG AND MFRONT AND MFRONT_QUERY)

  if(NOT DEFINED TFELHOME)
    execute_process(COMMAND ${TFEL_CONFIG} "--include-path"
      OUTPUT_VARIABLE TFEL_INCLUDE_PATH
      OUTPUT_STRIP_TRAILING_WHITESPACE
      )
     file(TO_CMAKE_PATH "${TFEL_INCLUDE_PATH}" TFEL_INCLUDE_PATH)
     cmake_path(GET TFEL_INCLUDE_PATH PARENT_PATH TFELHOME)
  endif()

  if (NOT DEFINED TFEL_DIR)
    # Trying to figure out TFEL_DIR
     set(TFEL_DIR "${TFELHOME}/share/tfel/cmake")
     list(APPEND CMAKE_PREFIX_PATH "${TFEL_DIR}")
  endif (NOT DEFINED TFEL_DIR)

  execute_process(COMMAND ${TFEL_CONFIG} "--cxx-standard"
      RESULT_VARIABLE TFEL_CXX_STANDARD_AVAILABLE
      OUTPUT_VARIABLE TFEL_CXX_STANDARD
      OUTPUT_STRIP_TRAILING_WHITESPACE
  )
  if(NOT TFEL_CXX_STANDARD_AVAILABLE EQUAL 0)
      message(FATAL_ERROR "tfel-config does not support --cxx-standard")
  endif()

  execute_process(COMMAND ${TFEL_CONFIG} "--version"
      OUTPUT_VARIABLE TFEL_VERSION_FULL
      OUTPUT_STRIP_TRAILING_WHITESPACE
      )
  message(STATUS "TFEL_VERSION_FULL: ${TFEL_VERSION_FULL}")
  string(REPLACE " " ";" TFEL_VERSION ${TFEL_VERSION_FULL})
  list(GET TFEL_VERSION 1 TFEL_VERSION)
  
  execute_process(COMMAND ${TFEL_CONFIG} "--python-version"
      RESULT_VARIABLE TFEL_PYTHON_BINDINGS
      OUTPUT_VARIABLE TFEL_PYTHON_VERSION
      OUTPUT_STRIP_TRAILING_WHITESPACE
      ERROR_QUIET
  )
  if(TFEL_PYTHON_BINDINGS EQUAL 0)
      set(TFEL_PYTHON_BINDINGS ON)
  else()
      set(TFEL_PYTHON_BINDINGS OFF)
  endif()
  
  execute_process(COMMAND ${TFEL_CONFIG} "--include-path"
      RESULT_VARIABLE TFEL_INCLUDE_PATH_RESULT
      OUTPUT_VARIABLE TFEL_INCLUDE_PATH
      OUTPUT_STRIP_TRAILING_WHITESPACE
      ERROR_QUIET
      )
  if(NOT TFEL_INCLUDE_PATH_RESULT EQUAL 0)
      message(FATAL_ERROR "call to tfel-config failed")
  endif()

  # this directory follows `LIB_SUFFIX`
  execute_process(COMMAND ${TFEL_CONFIG} "--library-path"
      OUTPUT_VARIABLE TFEL_LIBRARY_PATH
      OUTPUT_STRIP_TRAILING_WHITESPACE
      )
  foreach(lib ${tfel_libs})
     find_library(${lib}_LIBRARY ${lib}
                  HINTS ${TFEL_LIBRARY_PATH} ${TFELHOME} PATH_SUFFIXES bin lib
                  NO_DEFAULT_PATH)
     find_library(${lib}_LIBRARY ${lib} REQUIRED PATH_SUFFIXES bin lib)
     list(APPEND TFEL_LIBRARIES ${${lib}_LIBRARY})
  endforeach(lib)
   
  include(FindPackageHandleStandardArgs)
  find_package_handle_standard_args(TFEL DEFAULT_MSG
      TFEL_VERSION
      TFEL_INCLUDE_PATH
      TFEL_LIBRARIES
      TFEL_CXX_STANDARD
  )

  set(MGIS_HAVE_MFRONT_SUPPORT ON)

else(TFEL_CONFIG AND MFRONT AND MFRONT_QUERY)

  set(MGIS_HAVE_MFRONT_SUPPORT OFF)
  
endif(TFEL_CONFIG AND MFRONT AND MFRONT_QUERY)

if(DEFINED TFEL_DIR)
  foreach(lib ${tfel_libs})
    find_package(${lib} REQUIRED HINTS ${TFEL_DIR})
    find_package(${lib}Static HINTS ${TFEL_DIR})
  endforeach(lib)
  set(MGIS_HAVE_TFEL ON)
endif(DEFINED TFEL_DIR)