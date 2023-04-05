set(SBL_USE_LIBS CGAL MPFR GMP Boost Eigen cifpp)

find_package(SBL)

if (SBL_FOUND)

  include(${SBL_USE_FILE})
  if(NOT SBL_MISSING_DEPENDENCIES)
    create_sbl_application(test_Conformation_loader)
  endif()

endif()
