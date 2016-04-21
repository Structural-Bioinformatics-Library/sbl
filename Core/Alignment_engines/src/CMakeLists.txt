project(Binding_affinity_prediction)
cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS CGAL ESBTL Boost Seqan)
find_package(SBL)

if(SBL_FOUND)
  include(${SBL_USE_FILE})

  SET(CMAKE_CXX_FLAGS_DEBUG "${CMAKE_CXX_FLAGS_DEBUG} -W -Wall -Wextra -std=c++11 -g")
  SET(CMAKE_CXX_FLAGS_RELEASE "${CMAKE_CXX_FLAGS_RELEASE} -W -Wall -Wextra -std=c++11")

  add_executable(sbl-match_PDB_residues_and_atoms.exe sbl-match_PDB_residues_and_atoms.cpp)
  target_link_libraries(sbl-match_PDB_residues_and_atoms.exe ${SBL_COMMON_LIBS} )
endif()
