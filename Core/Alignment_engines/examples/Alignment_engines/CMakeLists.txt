cmake_minimum_required(VERSION 3.12)

set(SBL_USE_LIBS ESBTL CGAL MPFR GMP Boost Seqan)
find_package(SBL)
if(SBL_FOUND)

  include(${SBL_USE_FILE}) 

  #create_sbl_program(example_alignment_engine_sequences_simple)
  create_sbl_program(example_alignment_engine_sequences)
  create_sbl_program(example_alignment_engine_structures)
  create_sbl_program(example_alignment_sequences_module)
  create_sbl_program(example_alignment_structures_module)

endif()
