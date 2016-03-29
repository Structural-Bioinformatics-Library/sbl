cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS ESBTL CGAL MPFR GMP Boost)
find_package(SBL)
if(SBL_FOUND)

  include(${SBL_USE_FILE}) 

  create_sbl_program(test_alignment_engine_sequences)
  create_sbl_program(test_alignment_engine_structures)

  add_test(test_alignment_engine_sequences_tmp test_alignment_engine_sequences.exe)
  add_test(test_alignment_engine_structures_tmp test_alignment_engine_structures.exe)
  
  include(CTest)

endif()
