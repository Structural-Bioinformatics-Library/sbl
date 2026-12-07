cmake_minimum_required(VERSION 3.16)
project(Space_filling_model_coarse_graining)

set(SBL_USE_LIBS CGAL MPFR GMP Boost Eigen cifpp)
find_package(SBL)

if(SBL_FOUND)
  include(${SBL_USE_FILE})

  # Option of the package: incremental greedy algorithm (cmake -DSBL_INCREMENTAL_GREEDY=ON)
  if(SBL_INCREMENTAL_GREEDY)
    add_definitions(-DSBL_INCREMENTAL_GREEDY)
  endif()

  if(NOT SBL_MISSING_DEPENDENCIES)
    create_sbl_application(sbl-ballcovor-txt)
    create_sbl_application(sbl-ballcovor-pdb-U)
    create_sbl_application(sbl-ballcovor-pdb-A)
    create_sbl_application(sbl-ballcovor-pdb-C)
  endif()
endif()
