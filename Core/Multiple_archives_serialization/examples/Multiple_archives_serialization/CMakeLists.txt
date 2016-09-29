cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS Boost)
find_package(SBL)

if(SBL_FOUND)

  include(${SBL_USE_FILE}) 

  if(NOT SBL_INCOMPLETE_DEPENDENCIES)
    create_sbl_program(example_xml_serialization_non_intrusive)
    create_sbl_program(example_xml_serialization_splitted)
    create_sbl_program(example_multiple_archives_serialization_xml_oarchive)
    create_sbl_program(example_multiple_archives_serialization_xml_iarchive)

  endif()
endif()
