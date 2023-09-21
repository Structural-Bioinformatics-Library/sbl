set(SBL_USE_LIBS Boost)

find_package(SBL)

if (SBL_FOUND)

  include(${SBL_USE_FILE})

  if (SBL_INTEGRATION_TESTS)
    create_sbl_program(example_xml_serialization_non_intrusive)
    create_sbl_program(example_xml_serialization_splitted)
    create_sbl_program(example_multiple_archives_serialization_xml_oarchive)
    create_sbl_program(example_multiple_archives_serialization_xml_iarchive)

    add_test(example_multiple_archives_serialization_xml_oarchive example_multiple_archives_serialization_xml_oarchive.exe)
    #add_test(example_multiple_archives_serialization_xml_iarchive example_multiple_archives_serialization_xml_iarchive.exe)

  endif()
endif()
