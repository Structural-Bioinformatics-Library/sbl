cmake_minimum_required(VERSION 2.6)

#set(SBL_USE_LIBS ESBTL CGAL MPFR GMP Boost mpfi mpfr)
#set(SBL_USE_LIBS Boost OpenMP MPFI MPFR GMP Ipopt Eigen)
#set(SBL_USE_LIBS Boost Eigen MPFI MPFR GMP Ipopt OpenMP ESBTL CGAL pybind11)#LBFGSpp)
set(SBL_USE_LIBS Boost Eigen MPFI MPFR pybind11)

find_package(pybind11 REQUIRED)
#find_package(LAPACK REQUIRED)
#find_package(PythonInterp)
#find_package(PythonLibs)

message(${pybind11_VERSION})

if(${pybind11_VERSION} VERSION_LESS 2.2)
	add_definitions(-DSBL_PYBIND11_OLD=1)
endif()

#add_subdirectory(/home/achevall/projects/proj-soft/pybind11-master pybindbuild)

find_package(SBL)
find_package(Boost)
link_directories(${Boost_LIBRARY_DIRS})

SET(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -std=gnu++17 -ffast-math")
set(PYBIND11_CPP_STANDARD -std=c++17)

add_definitions(-DSBL_PYBIND11_VERSION=5)

if (SBL_FOUND)

  include(${SBL_USE_FILE})
  if(NOT SBL_MISSING_DEPENDENCIES)
    pybind11_add_module(WLPython MODULE sbl-wang-landau-math-function-python-bindings.cpp)
    #target_link_libraries(WLPython PRIVATE Boost)
    #target_link_libraries(WLPython ${SBL_COMMON_LIBS})

    # create_sbl_application(dialanine_figure_single_well)

    # create_sbl_application(energy_well_figures)
    # create_sbl_application(gaussian_figures)
    # create_sbl_application(boltzmann_energy_well_figures)
    # create_sbl_application(Ising_figures)
    # create_sbl_application(isotrop_energy_well_figures)
    # create_sbl_application(dual_energy_well_figures)
    # create_sbl_application(integral_figures)
    # create_sbl_application(dialanine_figure)
    # create_sbl_application(dialanine_figure_HESS)
    # create_sbl_application(dialanine_figure_darting)
    # create_sbl_application(dialanine_figure_single_well)
    # create_sbl_application(test)
    # create_sbl_application(test_move_sets)
    # create_sbl_application(convex_vol)


    #create_sbl_application(wl_force_field)
    #create_sbl_application(wl_BLN)
    #create_sbl_application(wl_BLN_hessian)
    #create_sbl_application(wl_well_hessian)
    #create_sbl_application(ala5_figure.cpp ala5_figure)
    #create_sbl_application(phipsi.cpp phipsi)
    #create_sbl_application(hessian_quencher.cpp hessian_quencher)
    #create_sbl_application(test_rollback_energy_well)
  endif()

endif()
