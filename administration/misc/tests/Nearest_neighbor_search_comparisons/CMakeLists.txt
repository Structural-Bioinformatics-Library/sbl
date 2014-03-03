cmake_minimum_required(VERSION 2.4.5)

set(CMAKE_ALLOW_LOOSE_LOOP_CONSTRUCTS true)

if ( COMMAND cmake_policy )
  cmake_policy( SET CMP0003 NEW )  
endif()

find_package(ABSSS)
find_package(CGAL COMPONENTS Core)
if (CGAL_FOUND AND ABSSS_FOUND)

  include(${ABSSS_USE_FILE})  
  include(${CGAL_USE_FILE})  
  include_directories($ENV{FLANN_ROOT}/include)
  link_directories($ENV{FLANN_ROOT}/lib)

  add_executable(compare_naive_to_LAESA.exe compare_naive_to_LAESA.cpp)
  add_executable(compare_naive_to_FLANN.exe compare_naive_to_FLANN.cpp)
  add_executable(compare_FLANN_to_FLANN.exe compare_FLANN_to_FLANN.cpp)
  target_link_libraries(compare_FLANN_to_FLANN.exe libflann_cpp.so)

else()

  message(STATUS "This program requires the ABS Software Suite, and will not be compiled.")

endif()
