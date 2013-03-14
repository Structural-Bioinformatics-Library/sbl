cmake_minimum_required(VERSION 2.4.5)

set(CMAKE_ALLOW_LOOSE_LOOP_CONSTRUCTS true)

if ( COMMAND cmake_policy )
  cmake_policy( SET CMP0003 NEW )  
endif()

find_package(CGAL)

if ( CGAL_FOUND )

  include( ${CGAL_USE_FILE} )

  include_directories ($ENV{ESBTL_INCLUDE} ./)

  include_directories (ABS-core/include ./)
  include_directories (ABS-models ./)
  

  add_executable(System_label_forest 
  		 ABS-core/examples/CSB/System_label_forest.cpp)
  add_executable(Molecular_interface_classifier 
  		 ABS-core/examples/CSB/Molecular_interface_classifier.cpp)
  add_executable(Molecular_interface_explorer 
  		 ABS-core/examples/CSB/Molecular_interface_explorer.cpp)
  add_executable(Molecular_interface_data_structures
  		 ABS-core/examples/CSB/Molecular_interface_data_structures.cpp)

  
  target_link_libraries(Molecular_interface_data_structures boost_serialization)
  
  
    
  add_executable(intervor.exe ABS-applications/intervor/blind/Application_manager.cpp ABS-applications/intervor/blind/intervor.cpp)

  target_link_libraries(intervor.exe boost_program_options boost_serialization)
  

else()
    message(STATUS "This program requires the CGAL library, and will not be compiled.")
endif()
