#-------------------------------------------------------------------------------
# This file is part of the RBD application
#-------------------------------------------------------------------------------
# Copy the example inputs into the build tree
file(GLOB EXAMPLE_FILES CONFIGURE_DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/*.json)
add_custom_target(examples ALL
                  COMMAND ${CMAKE_COMMAND} -E make_directory ${CMAKE_CURRENT_BINARY_DIR}
                  COMMAND ${CMAKE_COMMAND} -E copy ${EXAMPLE_FILES} ${CMAKE_CURRENT_BINARY_DIR})

# Regression tests against the stored "ref_condition"
foreach(name 2d matrix angles radians)
  add_test(NAME rbd_${name}
           COMMAND $<TARGET_FILE:test_rbd> rb_${name}.json
           WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
endforeach()
