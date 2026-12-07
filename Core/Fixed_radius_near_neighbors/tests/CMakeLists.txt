set(SBL_USE_LIBS CGAL MPFR GMP Boost)

find_package(SBL)

if (SBL_FOUND)

  include(${SBL_USE_FILE})

  if (SBL_UNIT_TESTS)

    create_sbl_program(test_fixed_radius_near_neighbors)
    add_test(test_fixed_radius_near_neighbors test_fixed_radius_near_neighbors.exe)

    create_sbl_program(test_fixed_radius_near_neighbors_grid)
    add_test(test_fixed_radius_near_neighbors_grid test_fixed_radius_near_neighbors_grid.exe)

    create_sbl_program(test_fixed_radius_near_neighbors_brute_force)
    add_test(test_fixed_radius_near_neighbors_brute_force test_fixed_radius_near_neighbors_brute_force.exe)

    create_sbl_program(test_fixed_radius_near_neighbors_kd_tree)
    add_test(test_fixed_radius_near_neighbors_kd_tree test_fixed_radius_near_neighbors_kd_tree.exe)

    create_sbl_program(test_fixed_radius_near_neighbors_Verlet_list)
    add_test(test_fixed_radius_near_neighbors_Verlet_list test_fixed_radius_near_neighbors_Verlet_list.exe)

  endif()
endif()
