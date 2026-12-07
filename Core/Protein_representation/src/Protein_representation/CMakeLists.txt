cmake_minimum_required(VERSION 3.16)
project(Protein_representation)

set(SBL_USE_LIBS RapidXML CGAL MPFR GMP Boost cifpp)
find_package(SBL)

if(SBL_FOUND)
  include(${SBL_USE_FILE})

  if(NOT SBL_MISSING_DEPENDENCIES)
    create_sbl_application(sbl-protein-info)
    create_sbl_application(sbl-collect-dihedral-angle-pairs)
    create_sbl_application(sbl-protein-ramachandran)
    create_sbl_application(sbl-molecular-system)
  endif()
endif()
