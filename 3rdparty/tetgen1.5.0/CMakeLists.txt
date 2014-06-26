project(Tetgen)

# Set  the minimum  required version  of cmake  for a  project.
cmake_minimum_required(VERSION 2.6)

add_definitions("-fPIC")
add_library(tet STATIC tetgen.cxx predicates.cxx)

# Set properties on a target. 
# We use this here to set -DTETLIBRARY for when compiling the
# library
set_target_properties(tet PROPERTIES "COMPILE_DEFINITIONS" TETLIBRARY)

install(TARGETS tet 
  RUNTIME DESTINATION bin
  LIBRARY DESTINATION lib
  ARCHIVE DESTINATION lib)

install(FILES tetgen.h DESTINATION include)

# generate config file
set(CONF_INCLUDE_DIRS "${CMAKE_INSTALL_PREFIX}/include")
set(CONF_LIBRARIES_DIRS "${CMAKE_INSTALL_PREFIX}/lib")
set(CONF_DEFINITIONS "-DTETLIBRARY")
set(CONF_CXX_FLAGS "-fPIC")
configure_file(tetgen-config.cmake.in "${PROJECT_BINARY_DIR}/tetgen-config.cmake" @ONLY)
install(FILES "${PROJECT_BINARY_DIR}/tetgen-config.cmake" DESTINATION "lib/tetgen" COMPONENT dev)
