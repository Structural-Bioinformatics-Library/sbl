set(SBL_USE_LIBS CGAL Boost MPFR GMP)
set(SBL_USE_OPT_LIBS LP_SOLVE)

find_package(SBL)

if(SBL_FOUND)

  include(${SBL_USE_FILE})

  if(SBL_INTEGRATION_TESTS)
  create_sbl_program(example_earth_mover_distance)
  create_sbl_program(example_earth_mover_distance_with_connectivity_constraints)
  create_sbl_program(example_earth_mover_distance_connectivity_constraints_checker) 
  create_sbl_program(example_earth_mover_distance_module) 

  add_test(example_earth_mover_distance example_earth_mover_distance.exe)
  add_test(example_earth_mover_distance_with_connectivity_constraints example_earth_mover_distance_with_connectivity_constraints.exe)
  add_test(example_earth_mover_distance_connectivity_constraints_checker example_earth_mover_distance_connectivity_constraints_checker.exe)
  add_test(example_earth_mover_distance_module example_earth_mover_distance_module.exe)

  endif()
endif()
