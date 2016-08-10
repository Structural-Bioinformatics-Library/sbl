cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS CGAL Gromacs Eigen Boost)
find_package(SBL)

if(SBL_FOUND)
  
  include(${SBL_USE_FILE})
  if(NOT SBL_INCOMPLETE_DEPENDENCIES)
    create_sbl_application(sbl-lrmsd-all-against-one)
    create_sbl_application(sbl-lrmsd-all-pairs)
    create_sbl_application(sbl-lrmsd-conformational-ensembles-intersection)
    create_sbl_application(sbl-lrmsd-conformational-ensembles-centroid-per-atom)
  endif()

endif()
