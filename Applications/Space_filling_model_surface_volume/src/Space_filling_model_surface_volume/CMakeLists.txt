project(Space_filling_model_surface_volume)

cmake_minimum_required(VERSION 3.12)
set(CMAKE_CXX_STANDARD 20)


find_package(cifpp)

set(SBL_USE_LIBS CGAL MPFR GMP Boost Eigen cifpp)
find_package(SBL)

if (SBL_FOUND)

  include(${SBL_USE_FILE})
  if(NOT SBL_MISSING_DEPENDENCIES)
    create_sbl_application(sbl-vorlume-txt)
    create_sbl_application(sbl-vorlume-pdb)
    target_link_libraries(sbl-vorlume-pdb.exe cifpp::cifpp)
    create_sbl_application(sbl-vorlume-pdb-whole-output)
    create_sbl_application(sbl-vorlume-pdb-sse)
  endif()

endif()
