cmake_minimum_required(VERSION 3.12)

set(SBL_USE_LIBS Boost)
find_package(SBL)

if(SBL_FOUND)

  include(${SBL_USE_FILE}) 
  create_sbl_program(example_xml_serialization_non_intrusive)
  create_sbl_program(example_xml_serialization_splitted)
  create_sbl_program(example_multiple_archives_serialization_xml_oarchive)
  create_sbl_program(example_multiple_archives_serialization_xml_iarchive)

endif()
