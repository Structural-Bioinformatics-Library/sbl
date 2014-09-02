project(Persistence_diagram)

cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS CGAL)
find_package(SBL)

if(SBL_FOUND)

  include(${SBL_USE_FILE}) 
  create_single_source_sbl_application(sbl-persistence-diagram-int-weight) 
  create_single_source_sbl_application(sbl-persistence-diagram-double-weight) 
  create_single_source_sbl_application(sbl-persistence-diagram-double-weight-with-info) 

endif()
