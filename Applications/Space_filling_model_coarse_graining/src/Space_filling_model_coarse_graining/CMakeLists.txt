project(Space_filling_model_coarse_graining)

cmake_minimum_required(VERSION 3.12)
set(CMAKE_CXX_STANDARD 20)

set(SBL_USE_LIBS CGAL MPFR GMP Boost Eigen cifpp)
find_package(SBL)

if(SBL_INCREMENTAL_GREEDY)
add_definitions(-DSBL_INCREMENTAL_GREEDY)
endif()

if (SBL_FOUND)

  include(${SBL_USE_FILE}) 

  if(NOT SBL_MISSING_DEPENDENCIES)
    create_sbl_application(sbl-ballcovor-txt)
    create_sbl_application(sbl-ballcovor-pdb-U)
    create_sbl_application(sbl-ballcovor-pdb-A)
    create_sbl_application(sbl-ballcovor-pdb-C)
  endif()

endif()
