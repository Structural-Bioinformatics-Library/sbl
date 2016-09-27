cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS Boost)
find_package(SBL)

if(SBL_FOUND)

  include(${SBL_USE_FILE}) 

  if(NOT SBL_INCOMPLETE_DEPENDENCIES)
    create_sbl_program(test_multiple_archives_serialization_xml_oarchive)
    create_sbl_program(test_multiple_archives_serialization_xml_iarchive)

    add_test(test_multiple_archives_serialization_xml_oarchive test_multiple_archives_serialization_xml_oarchive.exe)
    add_test(test_multiple_archives_serialization_xml_iarchive test_multiple_archives_serialization_xml_iarchive.exe)

    include(CTest)
  endif()

endif()
