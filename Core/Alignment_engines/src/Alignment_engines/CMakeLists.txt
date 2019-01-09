project(Binding_affinity_prediction)
cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS CGAL ESBTL Boost Seqan)
find_package(SBL)

if(SBL_FOUND)
  include(${SBL_USE_FILE})

  if(NOT SBL_MISSING_DEPENDENCIES)
    SET(CMAKE_CXX_FLAGS_DEBUG "${CMAKE_CXX_FLAGS_DEBUG} -std=c++14")
    SET(CMAKE_CXX_FLAGS_RELEASE "${CMAKE_CXX_FLAGS_RELEASE} -std=c++14")
    create_sbl_application(sbl-match-PDB-residues-and-atoms)
  endif()
endif()
