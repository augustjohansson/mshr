project( MSHR )

########################## Initialize cmake ############################
cmake_minimum_required(VERSION 2.6.2)
if("${CMAKE_MAJOR_VERSION}.${CMAKE_MINOR_VERSION}" VERSION_GREATER 2.6)
  if("${CMAKE_MAJOR_VERSION}.${CMAKE_MINOR_VERSION}.${CMAKE_PATCH_VERSION}" VERSION_GREATER 2.8.3)
    cmake_policy(VERSION 2.8.4)
  else()
    cmake_policy(VERSION 2.6)
  endif()
endif()

set( CMAKE_ALLOW_LOOSE_LOOP_CONSTRUCTS true )
 
if ( COMMAND cmake_policy )
  cmake_policy( SET CMP0003 NEW )  
endif()

# Builds CGAL and tetgen as static library and installs them
# in the build directory
add_subdirectory( 3rdparty )

# We are building mshr itself as an external project!  
# The reason is that cmake external project postpones configuration of
# the external project to compile time, making it impossible to get
# the configuration files of CGAL at configuration time. The
# workaround is to build mshr itself as an external project, thus
# postponing configuration of mshr till CGAL has been installed.

include(ExternalProject)

ExternalProject_Add(MSHR_IMPL
  SOURCE_DIR ${CMAKE_CURRENT_SOURCE_DIR}/mshr
  CMAKE_ARGS -DCMAKE_BUILD_TYPE=${CGAL_BUILD_TYPE} -DCMAKE_PREFIX_PATH="${CMAKE_BINARY_DIR}/external-install" -DCGAL_DIR=${CMAKE_BINARY_DIR}/external-install/lib/CGAL -Dtetgen_DIR=${CMAKE_BINARY_DIR}/external-install/lib/tetgen
  DEPENDS CGAL-4.4 tet
)
