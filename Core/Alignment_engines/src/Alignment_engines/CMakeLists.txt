project(Binding_affinity_prediction)
cmake_minimum_required(VERSION 3.12)
set(CMAKE_CXX_STANDARD 14)

set(SBL_USE_LIBS CGAL ESBTL Boost Seqan)
find_package(SBL)

if(SBL_FOUND)
  include(${SBL_USE_FILE})

  if(NOT SBL_MISSING_DEPENDENCIES)
    create_sbl_application(sbl-match-PDB-residues-and-atoms)
  endif()
endif()
