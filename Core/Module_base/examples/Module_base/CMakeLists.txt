cmake_minimum_required(VERSION 2.4.5)

set(CMAKE_ALLOW_LOOSE_LOOP_CONSTRUCTS true)

if ( COMMAND cmake_policy )
  cmake_policy( SET CMP0003 NEW )  
endif()

find_package(SBL)
find_package(CGAL)

if ( CGAL_FOUND AND SBL_FOUND )

  include(${SBL_USE_FILE}) 
  include(${CGAL_USE_FILE}) 

  add_executable(example_module_simple.exe example_module_simple.cpp)
  add_executable(example_module_with_file_loader.exe example_module_with_file_loader.cpp)
  add_executable(example_module_with_multiples.exe example_module_with_multiples.cpp)
  add_executable(example_module_alpha_complex.exe example_module_alpha_complex.cpp)
  add_executable(sbl-vorpack-ABW.exe sbl-vorpack-ABW.cpp)


  target_link_libraries(example_module_simple.exe ${SBL_COMMON_LIBS})
  target_link_libraries(example_module_with_file_loader.exe ${SBL_COMMON_LIBS})
  target_link_libraries(example_module_with_multiples.exe ${SBL_COMMON_LIBS})
  target_link_libraries(example_module_alpha_complex.exe ${SBL_COMMON_LIBS})
  target_link_libraries(sbl-vorpack-ABW.exe ${SBL_COMMON_LIBS})

else()

  message(STATUS "This program requires the CGAL and SBL libraries, and will not be compiled.")

endif()
