project(Protein_sequence_alignment)
cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS CGAL ESBTL Boost)
find_package(SBL)

if(SBL_FOUND)
  include(${SBL_USE_FILE})
  include_directories(/run/netsop/u/sop-nas2a/vol/home_abs/smarille/projects/proj-soft/sbl/Third_party_libraries/seqan/seqan-seqan-v2.0.0/include/)

  add_library(BaseLib Emboss_needle_alignment_wrapper.cpp Emboss_needle_markx10_alignment_loader.cpp)

  #SET(${SBL_COMMON_LIBS} "${SBL_COMMON_LIBS} BaseLib")
  SET(CMAKE_CXX_FLAGS_DEBUG "${CMAKE_CXX_FLAGS_DEBUG} -W -Wall -Wextra -g")
  SET(CMAKE_CXX_FLAGS_RELEASE "${CMAKE_CXX_FLAGS_RELEASE} -W -Wall -Wextra")
  #create_single_source_sbl_application(main)
  #target_link_libraries(main.exe, BaseLib)

  add_executable(align_PDB_sequences.exe align_PDB_sequences.cpp) 
  target_link_libraries(align_PDB_sequences.exe ${SBL_COMMON_LIBS} BaseLib)

endif()
