cmake_minimum_required(VERSION 3.12)

set(SBL_USE_LIBS Boost)
find_package(SBL)

if(SBL_FOUND)

  include(${SBL_USE_FILE}) 

  create_sbl_program(test_container_of_containers_iterator)  

  add_test(test_container_of_containers_iterator test_container_of_containers_iterator.exe)

  include(CTest)

endif()
