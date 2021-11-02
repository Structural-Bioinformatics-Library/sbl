cmake_minimum_required(VERSION 3.12)

set(SBL_USE_LIBS Boost)
find_package(SBL)
if(SBL_FOUND)

  include(${SBL_USE_FILE})  

  create_sbl_program(example_greedy_selection)
  create_sbl_program(example_greedy_selection_incremental)
endif()
