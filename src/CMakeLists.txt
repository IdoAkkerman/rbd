#-------------------------------------------------------------------------------
# This file is part of the RBD application
#-------------------------------------------------------------------------------
set(SOURCES
   linalg.cpp
   state.cpp
   rigid-body.cpp)

set(HEADERS
   linalg.hpp
   state.hpp
   rigid-body.hpp)

add_library(rbd ${SOURCES} ${HEADERS})
target_link_libraries(rbd PRIVATE ${LIBRARIES})
