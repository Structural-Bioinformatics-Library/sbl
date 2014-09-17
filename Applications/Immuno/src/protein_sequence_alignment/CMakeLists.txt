project(Protein_sequence_alignment)
cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS CGAL)
find_package(SBL)

if(SBL_FOUND)

  include(${SBL_USE_FILE})
  SET(CMAKE_CXX_FLAGS_DEBUG "${CMAKE_CXX_FLAGS_DEBUG} -W -Wall -Wextra")
  create_single_source_sbl_application(read_align_output)

endif()
