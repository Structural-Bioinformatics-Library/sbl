set(SBL_USE_LIBS RapidXML CGAL MPFR GMP Boost Eigen LBFGSpp cifpp)

find_package(SBL)

if(SBL_FOUND)

  include(${SBL_USE_FILE})
    ##### TESTS AWAITING c++20 to have auto in prototype feature under all architectures
    # create_sbl_application(dialanine_figure_single_well)

    # create_sbl_application(non_isotrop_energy_well_figures)
    # create_sbl_application(gaussian_figures)
    # create_sbl_application(boltzmann_energy_single_well_figures)
    # create_sbl_application(Ising_figures)
    # create_sbl_application(isotrop_energy_well_figures)
    # create_sbl_application(dual_energy_well_figures)
    # create_sbl_application(integral_figures)

    # create_sbl_application(dialanine_figure_single_well)
    # create_sbl_application(test_move_sets)

    #create_sbl_application(test_rollback_energy_well)
    
endif()
