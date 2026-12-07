#-------------------------------------------------------------------------------
# This file is part of the RBD application
#-------------------------------------------------------------------------------
set(SOURCES
   linalg.cpp
   io.cpp
   state.cpp
   rigid-body.cpp)

set(HEADERS
   linalg.hpp
   io.hpp
   state.hpp
   rigid-body.hpp)

add_library(rbd ${SOURCES} ${HEADERS})
# Eigen and nlohmann_json types appear in the public headers, hence PUBLIC
target_include_directories(rbd PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(rbd PUBLIC Eigen3::Eigen nlohmann_json::nlohmann_json)
