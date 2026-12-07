#-------------------------------------------------------------------------------
# This file is part of the RBD application
#-------------------------------------------------------------------------------
# Copy the example inputs into the build tree
file(GLOB EXAMPLE_FILES CONFIGURE_DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/*.json)
add_custom_target(examples ALL
                  COMMAND ${CMAKE_COMMAND} -E make_directory ${CMAKE_CURRENT_BINARY_DIR}
                  COMMAND ${CMAKE_COMMAND} -E copy ${EXAMPLE_FILES} ${CMAKE_CURRENT_BINARY_DIR})

# Coupled tests of the adapter (only when preCICE is available):
# precice_rbd together with a dummy fluid participant, in 2D and 3D
if (TARGET precice_rbd)
  file(GLOB COUPLING_FILES CONFIGURE_DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/coupling/*)
  add_custom_target(examples_coupling ALL
                    COMMAND ${CMAKE_COMMAND} -E make_directory ${CMAKE_CURRENT_BINARY_DIR}/coupling
                    COMMAND ${CMAKE_COMMAND} -E copy ${COUPLING_FILES} ${CMAKE_CURRENT_BINARY_DIR}/coupling)

  foreach(dim 2 3)
    add_test(NAME coupling_${dim}d
             COMMAND sh run.sh $<TARGET_FILE:precice_rbd> $<TARGET_FILE:test_coupling> ${dim}
             WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/coupling)
    set_tests_properties(coupling_${dim}d PROPERTIES TIMEOUT 120)
  endforeach()
endif ()

# Regression tests against the stored "ref_condition"
foreach(name 2d matrix angles radians)
  add_test(NAME rbd_${name}
           COMMAND $<TARGET_FILE:test_rbd> rb_${name}.json
           WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
endforeach()
