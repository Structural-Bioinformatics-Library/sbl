project(Wang-Landau)

cmake_minimum_required(VERSION 2.6)

#set(SBL_USE_LIBS ESBTL CGAL MPFR GMP Boost mpfi mpfr)
#set(SBL_USE_LIBS Boost OpenMP MPFI MPFR GMP Ipopt Eigen)
set(SBL_USE_LIBS Boost Eigen MPFI MPFR GMP Ipopt OpenMP ESBTL LibXml2 CGAL RapidXML)



SET(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -std=gnu++17 -ffast-math")

find_package(SBL)

if (SBL_FOUND)

  include(${SBL_USE_FILE})
  if(NOT SBL_MISSING_DEPENDENCIES)
    create_sbl_application(energy_well_figures)
    create_sbl_application(dual_energy_well_figures)
    create_sbl_application(integral_figures)
    create_sbl_application(dialanine_figure)
    create_sbl_application(dialanine_figure_HESS)
    create_sbl_application(dialanine_figure_darting)
    create_sbl_application(test)
    create_sbl_application(convex_vol)
    create_sbl_application(wl_force_field)
    create_sbl_application(wl_BLN)
    create_sbl_application(wl_BLN_hessian)
    create_sbl_application(wl_well_hessian)
    create_sbl_application(ala5_figure.cpp ala5_figure)
    create_sbl_application(phipsi.cpp phipsi)
    create_sbl_application(hessian_quencher.cpp hessian_quencher)
  endif()

endif()

#find_package(SFML REQUIRED system window graphics)

#if(SFML_FOUND)
  #include_directories(${SFML_INCLUDE_DIR})
  #target_link_libraries(test.exe ${SFML_LIBRARIES})
#endif()
