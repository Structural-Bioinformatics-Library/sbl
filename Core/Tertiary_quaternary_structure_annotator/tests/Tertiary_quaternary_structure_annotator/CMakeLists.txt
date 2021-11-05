cmake_minimum_required(VERSION 3.12)

set(SBL_USE_LIBS ESBTL CGAL MPFR GMP Boost)
find_package(SBL)

if ( SBL_FOUND )

  include(${SBL_USE_FILE}) 
  create_sbl_program(test_tertiary_quaternary_structure_annotator_chains)
  create_sbl_program(test_tertiary_quaternary_structure_annotator_domains)
  create_sbl_program(test_tertiary_quaternary_structure_annotator_module)

  file(GLOB TEST_DATA_SET RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}/data" "${CMAKE_CURRENT_SOURCE_DIR}/data/*pdb")
  foreach(f ${TEST_DATA_SET})
    get_filename_component(name ${f} NAME_WE)
    add_test(test_tertiary_quaternary_structure_annotator_chains_${name} test_tertiary_quaternary_structure_annotator_chains.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/${name}.pdb")
    add_test(test_tertiary_quaternary_structure_annotator_domains_${name} test_tertiary_quaternary_structure_annotator_domains.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/${name}.pdb" "${CMAKE_CURRENT_SOURCE_DIR}/data/${name}.spec")
    add_test(test_tertiary_quaternary_structure_annotator_module_${name} test_tertiary_quaternary_structure_annotator_module.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/${name}.pdb")
  endforeach()
  
  include(CTest)
endif()
