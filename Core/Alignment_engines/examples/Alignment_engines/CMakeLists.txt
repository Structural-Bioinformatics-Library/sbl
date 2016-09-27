cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS ESBTL CGAL MPFR GMP Boost Seqan)
find_package(SBL)
if(SBL_FOUND)

  include(${SBL_USE_FILE}) 

  if(NOT SBL_INCOMPLETE_DEPENDENCIES)
    #create_sbl_program(example_alignment_engine_sequences_simple)
    create_sbl_program(example_alignment_engine_sequences)
    create_sbl_program(example_alignment_engine_structures)
    create_sbl_program(example_alignment_sequences_module)
    create_sbl_program(example_alignment_structures_module)
  endif()

endif()
