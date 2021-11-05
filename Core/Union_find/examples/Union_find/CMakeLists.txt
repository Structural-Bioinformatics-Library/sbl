cmake_minimum_required(VERSION 3.12)

find_package(SBL)

if(SBL_FOUND)

  include(${SBL_USE_FILE})  

  if(NOT SBL_INCOMPLETE_DEPENDENCIES)
    create_sbl_program(example_union_find_default)
    create_sbl_program(example_union_find_contains)  
    create_sbl_program(example_union_find_contains_with_map)  
    create_sbl_program(example_union_find_specializes)  
  endif()

endif()
