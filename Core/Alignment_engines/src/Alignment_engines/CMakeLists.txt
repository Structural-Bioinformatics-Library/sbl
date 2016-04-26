project(Binding_affinity_prediction)
cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS CGAL ESBTL Boost Seqan)
find_package(SBL)

if(SBL_FOUND)
  include(${SBL_USE_FILE})
  create_sbl_application(sbl-match-PDB-residues-and-atoms)
endif()
