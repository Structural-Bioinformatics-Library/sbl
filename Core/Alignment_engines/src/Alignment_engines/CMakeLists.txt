cmake_minimum_required(VERSION 3.16)
project(Alignment_engines)

set(SBL_USE_LIBS CGAL Boost MPFR GMP cifpp SeqAn)
find_package(SBL)

if(SBL_FOUND)
  include(${SBL_USE_FILE})

  if(NOT SBL_MISSING_DEPENDENCIES)
    create_sbl_application(sbl-match-PDB-residues-and-atoms)
    create_sbl_application(sbl-test-msa-ds)
  endif()
endif()
