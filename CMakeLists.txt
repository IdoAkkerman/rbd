#-------------------------------------------------------------------------------
# This file is part of the RBD application
#-------------------------------------------------------------------------------
cmake_minimum_required(VERSION 3.14...4.99)   # 3.14: FetchContent_MakeAvailable
project("Rigid-Body Dynamics" LANGUAGES CXX)

#-------------------------------------------------------------------------------
# Prohibit in-source builds
#-------------------------------------------------------------------------------
if ("${CMAKE_SOURCE_DIR}" STREQUAL "${CMAKE_BINARY_DIR}")
  message(FATAL_ERROR "In-source builds are prohibited.")
endif ()

#-------------------------------------------------------------------------------
# Defaults
#-------------------------------------------------------------------------------
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Release by default (single-configuration generators such as make/ninja)
if (NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
  set_property(CACHE CMAKE_BUILD_TYPE PROPERTY STRINGS
               Debug Release RelWithDebInfo MinSizeRel)
endif ()
message(STATUS "Build type: ${CMAKE_BUILD_TYPE}")

#-------------------------------------------------------------------------------
# Add preCICE: only needed for the adapter (precice_rbd), not for the library
# and the tests. Required when PRECICE_DIR is given, optional otherwise.
#-------------------------------------------------------------------------------
if (DEFINED PRECICE_DIR)
  # Use exactly this installation, do not fall back to a system one
  find_package(precice 3 REQUIRED NO_DEFAULT_PATH
               PATHS "${PRECICE_DIR}" "${PRECICE_DIR}/lib/cmake/precice")
else ()
  find_package(precice 3 QUIET)
endif ()

if (precice_FOUND)
  message(STATUS "Found precice config in: ${precice_DIR} (version ${precice_VERSION})")
else ()
  message(STATUS "preCICE not found: precice_rbd is not built "
                 "(set PRECICE_DIR to build it)")
endif ()

#-------------------------------------------------------------------------------
# Add Eigen (header only; also a build requirement of preCICE itself)
#   apt install libeigen3-dev
#-------------------------------------------------------------------------------
find_package(Eigen3 3.3 REQUIRED NO_MODULE)
message(STATUS "Found Eigen3 config in: ${Eigen3_DIR} (version ${Eigen3_VERSION})")

#-------------------------------------------------------------------------------
# Add nlohmann/json (header only)
#   apt install nlohmann-json3-dev
# If no installed version is found, it is downloaded at configure time.
#-------------------------------------------------------------------------------
find_package(nlohmann_json 3.10 QUIET)
if (nlohmann_json_FOUND)
  message(STATUS "Found nlohmann_json config in: ${nlohmann_json_DIR} (version ${nlohmann_json_VERSION})")
else ()
  message(STATUS "nlohmann_json not found: downloading it with FetchContent")
  if (POLICY CMP0135)
    cmake_policy(SET CMP0135 NEW)
  endif ()
  include(FetchContent)
  # SHA-256 as published in the release notes of v3.11.3
  FetchContent_Declare(json
    URL https://github.com/nlohmann/json/releases/download/v3.11.3/json.tar.xz
    URL_HASH SHA256=d6c65aca6b1ed68e7a182f4757257b107ae403032760ed6ef121c9d55e81757d)
  FetchContent_MakeAvailable(json)
endif ()

#-------------------------------------------------------------------------------
# Build library (rbd) and executables
#-------------------------------------------------------------------------------
add_subdirectory(src)

# preCICE adapter: the only target that needs preCICE
if (precice_FOUND)
  add_executable(precice_rbd src/precice_rbd.cpp)
  target_link_libraries(precice_rbd PRIVATE rbd precice::precice)
  install(TARGETS precice_rbd DESTINATION bin)

  # Dummy fluid participant to test the adapter (see examples/coupling)
  add_executable(test_coupling src/test_coupling.cpp)
  target_link_libraries(test_coupling PRIVATE rbd precice::precice)
endif ()

# Stand-alone test driver (a test, not installed)
add_executable(test_rbd src/test_rbd.cpp)
target_link_libraries(test_rbd PRIVATE rbd)

# Tests against exact solutions
add_executable(test_exact src/test_exact.cpp)
target_link_libraries(test_exact PRIVATE rbd)

# Tests of the input validation
add_executable(test_input src/test_input.cpp)
target_link_libraries(test_input PRIVATE rbd)

#-------------------------------------------------------------------------------
# Tests and examples
#-------------------------------------------------------------------------------
enable_testing()
add_test(NAME exact COMMAND $<TARGET_FILE:test_exact>)
add_test(NAME input COMMAND $<TARGET_FILE:test_input>)
add_subdirectory(examples)


