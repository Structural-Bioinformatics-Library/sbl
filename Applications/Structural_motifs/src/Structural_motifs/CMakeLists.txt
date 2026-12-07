cmake_minimum_required(VERSION 3.16)
project(Structural_motifs)

set(SBL_USE_LIBS CGAL MPFR GMP Boost cifpp SeqAn Eigen)
find_package(SBL)

if(SBL_FOUND)
  include(${SBL_USE_FILE})

  if(NOT SBL_MISSING_DEPENDENCIES)
    create_sbl_application(sbl-structural-motifs-chains-apurva)
    create_sbl_application(sbl-structural-motifs-chains-kpax)
    create_sbl_application(sbl-structural-motifs-conformations)
  endif()
endif()
