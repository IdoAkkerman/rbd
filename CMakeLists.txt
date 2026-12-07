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

#-------------------------------------------------------------------------------
# Add Precice
#-------------------------------------------------------------------------------
find_package(precice 3 REQUIRED
             HINTS "${PRECICE_DIR}" "${PRECICE_DIR}/lib/cmake/precice")
message(STATUS "Found precice config in: ${precice_DIR} (version ${precice_VERSION})")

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
  FetchContent_Declare(json
    URL https://github.com/nlohmann/json/releases/download/v3.11.3/json.tar.xz)
  FetchContent_MakeAvailable(json)
endif ()

#-------------------------------------------------------------------------------
# Build library (rbd) and executables
#-------------------------------------------------------------------------------
add_subdirectory(src)

# preCICE adapter: the only target that needs preCICE
add_executable(precice_rbd src/precice_rbd.cpp)
target_link_libraries(precice_rbd PRIVATE rbd precice::precice)
install(TARGETS precice_rbd DESTINATION bin)

# Stand-alone test driver
add_executable(test_rbd src/test_rbd.cpp)
target_link_libraries(test_rbd PRIVATE rbd)
install(TARGETS test_rbd DESTINATION bin)

# Tests against exact solutions
add_executable(test_exact src/test_exact.cpp)
target_link_libraries(test_exact PRIVATE rbd)

#-------------------------------------------------------------------------------
# Tests and examples
#-------------------------------------------------------------------------------
enable_testing()
add_test(NAME exact COMMAND $<TARGET_FILE:test_exact>)
add_subdirectory(examples)


