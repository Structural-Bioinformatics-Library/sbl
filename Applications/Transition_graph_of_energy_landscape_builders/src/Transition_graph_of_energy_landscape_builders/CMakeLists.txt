cmake_minimum_required(VERSION 3.16)
project(Transition_graph_of_energy_landscape_builders)

set(SBL_USE_LIBS CGAL Eigen Boost MPFR GMP cifpp)
find_package(SBL)

if(SBL_FOUND)
  include(${SBL_USE_FILE})

  if(NOT SBL_MISSING_DEPENDENCIES)
    create_sbl_application(sbl-tg-builder-lrmsd)
    create_sbl_application(sbl-tg-builder-euclid)
  endif()
endif()
