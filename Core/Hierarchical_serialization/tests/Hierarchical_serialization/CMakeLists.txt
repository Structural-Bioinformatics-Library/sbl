cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS Boost)
find_package(SBL)

if(SBL_FOUND)

  include(${SBL_USE_FILE}) 

  create_sbl_program(test_hierarchical_serialization_xml_oarchive)
  create_sbl_program(test_hierarchical_serialization_xml_iarchive)

  add_test(test_hierarchical_serialization_xml_oarchive test_hierarchical_serialization_xml_oarchive.exe)
  add_test(test_hierarchical_serialization_xml_iarchive test_hierarchical_serialization_xml_iarchive.exe)

  include(CTest)

endif()
