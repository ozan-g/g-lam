cmake_minimum_required(VERSION 3.15)

# The version lives in include/glam/version.hpp (single source of truth).
file(STRINGS "${CMAKE_CURRENT_SOURCE_DIR}/include/glam/version.hpp" _glam_ver REGEX "#define GLAM_VERSION_STRING")
string(REGEX MATCH "[0-9]+\\.[0-9]+\\.[0-9]+" GLAM_VERSION "${_glam_ver}")

project(glam VERSION ${GLAM_VERSION} DESCRIPTION "Fast, robust Lambert solver with exact sensitivities" LANGUAGES CXX)

include(GNUInstallDirs)
include(CMakePackageConfigHelpers)

set(GLAM_IS_TOP_LEVEL OFF)
if(CMAKE_CURRENT_SOURCE_DIR STREQUAL CMAKE_SOURCE_DIR)
  set(GLAM_IS_TOP_LEVEL ON)
endif()

option(GLAM_BUILD_C_LIBRARY "Build the C shared library (libglam)" ON)
option(GLAM_DIRECT "Build the table-only solver into the C library (GCC or Clang, Linux or macOS)" ON)
option(GLAM_BUILD_TESTS "Build the unit tests" ${GLAM_IS_TOP_LEVEL})
option(GLAM_BUILD_EXAMPLES "Build the C and C++ examples" ${GLAM_IS_TOP_LEVEL})
option(GLAM_INSTALL "Generate install and package-config rules" ${GLAM_IS_TOP_LEVEL})
option(GLAM_NATIVE "Optimise for the build machine (-march=native / -mcpu=native); not for redistributable binaries" OFF)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

find_package(Threads REQUIRED)

# ---------------------------------------------------------------------------- header-only library
add_library(glam INTERFACE)
add_library(glam::glam ALIAS glam)
target_include_directories(glam INTERFACE
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
  $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>)
target_compile_features(glam INTERFACE cxx_std_17)
target_link_libraries(glam INTERFACE Threads::Threads)

# Flags for the targets built here (not imposed on consumers of the header-only target).
set(_glam_opt "")
if(MSVC)
  list(APPEND _glam_opt /fp:precise /W4)
else()
  # IEEE semantics are required (no -ffast-math); FMA contraction is allowed (default).
  list(APPEND _glam_opt -Wall -Wextra)
  if(GLAM_NATIVE)
    include(CheckCXXCompilerFlag)
    check_cxx_compiler_flag(-march=native _glam_has_march)
    if(_glam_has_march)
      list(APPEND _glam_opt -march=native)
    else()
      list(APPEND _glam_opt -mcpu=native)
    endif()
  endif()
endif()

# ---------------------------------------------------------------------------- C shared library
if(GLAM_BUILD_C_LIBRARY)
  add_library(glam_c SHARED src/glam_c.cpp src/glam_isa.cpp src/glam_direct.cpp)
  # The kernel file is built for AVX2 + FMA on x86-64 and entered only after a run-time check. Without
  # fused contraction by the compiler, single and batch calls return the same bits on every platform.
  if(MSVC)
    if(CMAKE_SYSTEM_PROCESSOR MATCHES "AMD64|x86_64|x64")
      set(_glam_isa /arch:AVX2)
    endif()
  else()
    set(_glam_isa -ffp-contract=off)
    if(APPLE)
      set(_glam_isa "-ffp-contract=off -Xarch_x86_64 -mavx2 -Xarch_x86_64 -mfma -Wno-unused-command-line-argument")
    elseif(CMAKE_SYSTEM_PROCESSOR MATCHES "AMD64|x86_64|x64|amd64")
      set(_glam_isa "-ffp-contract=off -mavx2 -mfma")
    endif()
  endif()
  set_source_files_properties(src/glam_isa.cpp src/glam_direct.cpp PROPERTIES COMPILE_FLAGS "${_glam_isa}")
  # The direct solver reads its solutions from tables that are embedded in the library (about 9 MB). It needs GCC or Clang on
  # Linux or macOS; elsewhere, or when switched off, the library uses the solver of glam_isa.cpp.
  if(GLAM_DIRECT AND NOT MSVC AND NOT WIN32)
    file(GLOB _glam_tables CONFIGURE_DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/src/direct/*.bin)
    set_source_files_properties(src/glam_direct.cpp PROPERTIES
      COMPILE_DEFINITIONS "GLAM_TABLE_DIR=\"${CMAKE_CURRENT_SOURCE_DIR}/src/direct\""
      OBJECT_DEPENDS "${_glam_tables}")
  endif()
  if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
    set_source_files_properties(src/glam_c.cpp PROPERTIES COMPILE_FLAGS -ffp-contract=off)
  endif()
  add_library(glam::glam_c ALIAS glam_c)
  target_link_libraries(glam_c PRIVATE glam)
  target_include_directories(glam_c PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>)
  target_compile_definitions(glam_c PRIVATE GLAM_BUILDING_LIBRARY)
  target_compile_options(glam_c PRIVATE ${_glam_opt})
  set_target_properties(glam_c PROPERTIES
    OUTPUT_NAME glam
    CXX_VISIBILITY_PRESET hidden
    VISIBILITY_INLINES_HIDDEN ON
    WINDOWS_EXPORT_ALL_SYMBOLS OFF)
  if(NOT SKBUILD)
    # versioned shared object for system installs (a Python wheel ships a single unversioned file)
    set_target_properties(glam_c PROPERTIES VERSION ${PROJECT_VERSION} SOVERSION ${PROJECT_VERSION_MAJOR})
  endif()
endif()

# ---------------------------------------------------------------------------- Python package
# Built by scikit-build-core (pip install .): the shared library goes into the glam package.
if(SKBUILD)
  install(TARGETS glam_c
    LIBRARY DESTINATION geelam
    RUNTIME DESTINATION geelam
    ARCHIVE DESTINATION geelam/lib)
  return()
endif()

# ---------------------------------------------------------------------------- tests, examples
if(GLAM_BUILD_TESTS)
  enable_testing()
  add_subdirectory(tests/cpp)
endif()
if(GLAM_BUILD_EXAMPLES)
  add_subdirectory(examples)
endif()

# ---------------------------------------------------------------------------- install / export
if(GLAM_INSTALL)
  install(DIRECTORY include/glam DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
  set(_targets glam)
  if(GLAM_BUILD_C_LIBRARY)
    list(APPEND _targets glam_c)
  endif()
  install(TARGETS ${_targets} EXPORT glamTargets
    LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
    ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
    INCLUDES DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
  install(EXPORT glamTargets NAMESPACE glam:: DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/glam)
  configure_package_config_file(cmake/glamConfig.cmake.in
    ${CMAKE_CURRENT_BINARY_DIR}/glamConfig.cmake
    INSTALL_DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/glam)
  write_basic_package_version_file(${CMAKE_CURRENT_BINARY_DIR}/glamConfigVersion.cmake
    VERSION ${PROJECT_VERSION} COMPATIBILITY AnyNewerVersion)
  install(FILES ${CMAKE_CURRENT_BINARY_DIR}/glamConfig.cmake ${CMAKE_CURRENT_BINARY_DIR}/glamConfigVersion.cmake
    DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/glam)
  configure_file(cmake/glam.pc.in ${CMAKE_CURRENT_BINARY_DIR}/glam.pc @ONLY)
  install(FILES ${CMAKE_CURRENT_BINARY_DIR}/glam.pc DESTINATION ${CMAKE_INSTALL_LIBDIR}/pkgconfig)
endif()
