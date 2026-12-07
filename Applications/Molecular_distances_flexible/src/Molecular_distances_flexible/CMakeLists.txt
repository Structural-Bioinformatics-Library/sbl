cmake_minimum_required(VERSION 3.16)
project(Molecular_distances_flexible)

set(SBL_USE_LIBS CGAL Boost MPFR GMP cifpp SeqAn Eigen)
find_package(SBL)

if(SBL_FOUND)
  include(${SBL_USE_FILE})

  if(NOT SBL_MISSING_DEPENDENCIES)
    create_sbl_application(sbl-rmsd-flexible-proteins-apurva)
    create_sbl_application(sbl-rmsd-flexible-proteins-kpax)
    create_sbl_application(sbl-rmsd-flexible-conformations)
    create_sbl_application(sbl-rmsd-flexible-motifs)
  endif()
endif()
