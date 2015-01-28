cmake_minimum_required(VERSION 2.6)

# set(SBL_USE_LIBS CGAL Eigen)
set(SBL_USE_LIBS ESBTL CGAL MPFI MPFR GMP Boost)
find_package(SBL)

if(SBL_FOUND)
  
  include(${SBL_USE_FILE})
  create_sbl_application(sbl-lrmsd-conformations)
  create_sbl_application(sbl-lrmsd-symmetric-difference)
  create_sbl_application(sbl-lrmsd-pdb)
  create_sbl_application(sbl-lrmsd-all-distances)
  create_sbl_application(sbl-centroid-conformations)
  create_sbl_application(sbl-lrmsd-pdb-chirality)

endif()
