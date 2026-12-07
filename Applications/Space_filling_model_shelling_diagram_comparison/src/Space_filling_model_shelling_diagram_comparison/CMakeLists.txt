cmake_minimum_required(VERSION 3.16)
project(Space_filling_model_shelling_diagram_comparison)

set(SBL_USE_LIBS CGAL MPFR GMP Boost Eigen)
find_package(SBL)

if(SBL_FOUND)
  include(${SBL_USE_FILE})

  if(NOT SBL_MISSING_DEPENDENCIES)
    create_sbl_application(sbl-compatch)
  endif()
endif()
