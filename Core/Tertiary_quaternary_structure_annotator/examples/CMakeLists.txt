set(SBL_USE_LIBS CGAL MPFR GMP Boost cifpp)

find_package(SBL)

if ( SBL_FOUND )

  include(${SBL_USE_FILE})

  if (SBL_INTEGRATION_TESTS)
    create_sbl_program(example_tertiary_quaternary_structure_annotator_chains)
    create_sbl_program(example_tertiary_quaternary_structure_annotator_domains)
    #TODO: serialize issues
    #create_sbl_program(example_tertiary_quaternary_structure_annotator_module)

    set(DATA_DIR ${CMAKE_CURRENT_SOURCE_DIR}/../data)
    file(GLOB TEST_DATA_SET RELATIVE "${DATA_DIR}" "${DATA_DIR}/*.pdb")
    foreach(f ${TEST_DATA_SET})
      get_filename_component(name ${f} NAME_WE)
      add_test(example_tertiary_quaternary_structure_annotator_chains_${name} example_tertiary_quaternary_structure_annotator_chains.exe "${DATA_DIR}/${name}.pdb")
      add_test(example_tertiary_quaternary_structure_annotator_domains_${name} example_tertiary_quaternary_structure_annotator_domains.exe "${DATA_DIR}/${name}.pdb" "${DATA_DIR}/${name}.spec")
      #add_test(example_tertiary_quaternary_structure_annotator_module_${name} example_tertiary_quaternary_structure_annotator_module.exe "${DATA_DIR}/${name}.pdb")
    endforeach()

  endif()
endif()
