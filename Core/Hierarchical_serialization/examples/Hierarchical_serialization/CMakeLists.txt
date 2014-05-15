cmake_minimum_required(VERSION 2.4.5)

set(CMAKE_ALLOW_LOOSE_LOOP_CONSTRUCTS true)


if ( COMMAND cmake_policy )
  cmake_policy( SET CMP0003 NEW )  
endif()

find_package(SBL)

if (SBL_FOUND)

  include(${SBL_USE_FILE}) 

  add_executable(example_xml_serialization_non_intrusive.exe example_xml_serialization_non_intrusive.cpp)
  add_executable(example_xml_serialization_splitted.exe example_xml_serialization_splitted.cpp)
  add_executable(example_hierarchical_serialization_xml_oarchive.exe example_hierarchical_serialization_xml_oarchive.cpp)
  add_executable(example_hierarchical_serialization_xml_iarchive.exe example_hierarchical_serialization_xml_iarchive.cpp)

  target_link_libraries(example_xml_serialization_non_intrusive.exe boost_serialization)
  target_link_libraries(example_xml_serialization_splitted.exe boost_serialization)
  target_link_libraries(example_hierarchical_serialization_xml_oarchive.exe boost_serialization)
  target_link_libraries(example_hierarchical_serialization_xml_iarchive.exe boost_serialization)

else()

  message(STATUS "This program requires theSBL library, and will not be compiled.")

endif()
