# Downstream-project test (see ci.yml).
cmake_minimum_required(VERSION 3.15)
project(glam_consumer LANGUAGES C CXX)
# Two ways to consume g-lam: an installed package (find_package), or the source tree as a
# subproject (add_subdirectory / FetchContent): configure with -DGLAM_SOURCE_DIR=<path to g-lam>.
if(GLAM_SOURCE_DIR)
  add_subdirectory(${GLAM_SOURCE_DIR} glam-build)
else()
  find_package(glam 1.0 CONFIG REQUIRED)
endif()
add_executable(consumer_cpp main.cpp)
target_link_libraries(consumer_cpp PRIVATE glam::glam)        # header-only C++ API
add_executable(consumer_tables tables.cpp)
target_link_libraries(consumer_tables PRIVATE glam::tables)   # the same API with the solution tables
add_executable(consumer_c main.c)
target_link_libraries(consumer_c PRIVATE glam::glam_c)        # C shared library
enable_testing()
add_test(NAME consumer_cpp COMMAND consumer_cpp)
add_test(NAME consumer_c COMMAND consumer_c)
add_test(NAME consumer_tables COMMAND consumer_tables)
