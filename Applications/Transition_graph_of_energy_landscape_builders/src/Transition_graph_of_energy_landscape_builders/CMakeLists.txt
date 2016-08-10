cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS ESBTL CGAL Boost)
find_package(SBL)

if (SBL_FOUND)

  include( ${SBL_USE_FILE} )

  if(NOT SBL_INCOMPLETE_DEPENDENCIES)
    create_sbl_application(sbl-tg-builder-lrmsd)
    create_sbl_application(sbl-tg-builder-euclid)
  endif()
  
endif()

