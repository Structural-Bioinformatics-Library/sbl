cmake_minimum_required(VERSION 3.12)

set(SBL_USE_LIBS CGAL Eigen Boost MPFR GMP cifpp)
set(SBL_USE_OPT_LIBS Gromacs)
find_package(SBL)

if(SBL_FOUND)
  
  include(${SBL_USE_FILE})
  if(NOT SBL_MISSING_DEPENDENCIES)
    create_sbl_application(sbl-lrmsd-for-pdb-list)
    create_sbl_application(sbl-lrmsd-for-pdb-pair)
    create_sbl_application(sbl-lrmsd-for-pdb-models)
    create_sbl_application(sbl-lrmsd-all-against-one)
    create_sbl_application(sbl-lrmsd-all-pairs)
    create_sbl_application(sbl-lrmsd-conformational-ensembles-intersection)
    create_sbl_application(sbl-lrmsd-conformational-ensembles-centroid-per-atom)
    create_sbl_application(sbl-lrmsd-internal-distance-calphas)
    create_sbl_application(sbl-binet-cauchy-for-pdb-list)
    create_sbl_application(sbl-binet-cauchy-for-pdb-pairs)
  endif()
  
endif()
