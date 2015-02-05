cmake_minimum_required(VERSION 2.6)

find_package(BLN)
find_package(CGAL)

if(BLN_FOUND)

  include(${BLN_USE_FILE})
  include(${CGAL_USE_FILE})

  
  add_executable(BLN_energy.exe BLN_energy.cpp)
  target_link_libraries(BLN_energy.exe BLN)

endif()
