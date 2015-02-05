cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS Boost)
find_package(SBL)
if (SBL_FOUND)

  include( ${SBL_USE_FILE} )

  create_sbl_program(example_Morse_theory_based_watershed_transform)
  create_sbl_program(example_MSW_CC)

endif()

