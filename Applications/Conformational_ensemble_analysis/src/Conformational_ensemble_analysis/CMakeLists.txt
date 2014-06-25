project(Conformational_ensemble_analysis)

cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS CGAL Eigen)
find_package(SBL)

if(SBL_FOUND)

  include( ${SBL_USE_FILE} )
  create_single_source_sbl_application(analyse_conformational_ensemble)

endif()

