cmake_minimum_required(VERSION 2.4.5)

set(CMAKE_ALLOW_LOOSE_LOOP_CONSTRUCTS true)


set(SBL_USE_LIBS Eigen CGAL)
find_package(SBL)

if(SBL_FOUND)
  
  include(${SBL_USE_FILE})

  create_sbl_program(sbl-lrmsd-cartesian-product)
  create_sbl_program(sbl-lrmsd-achiral-symmetric-difference)
  #add_executable(sbl-lrmsd-conformations.exe sbl-lrmsd-conformations.cpp)
  #add_executable(sbl-lrmsd-symmetric-difference.exe sbl-lrmsd-symmetric-difference.cpp)
  #add_executable(sbl-lrmsd-pdb.exe sbl-lrmsd-pdb.cpp)

  #target_link_libraries(sbl-lrmsd-conformations.exe ${SBL_COMMON_LIBS})
  #target_link_libraries(sbl-lrmsd-symmetric-difference.exe ${SBL_COMMON_LIBS})
  #target_link_libraries(sbl-lrmsd-pdb.exe ${SBL_COMMON_LIBS})

  #install(TARGETS sbl-lrmsd-conformations.exe DESTINATION "${CMAKE_INSTALL_PREFIX}/bin")
  #install(TARGETS sbl-lrmsd-symmetric-difference.exe DESTINATION "${CMAKE_INSTALL_PREFIX}/bin")
  #install(TARGETS sbl-lrmsd-pdb.exe DESTINATION "${CMAKE_INSTALL_PREFIX}/bin")

endif()
