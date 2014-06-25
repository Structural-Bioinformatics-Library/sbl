#This modules tries to find SBL
# Once done this will define
#
#  SBL_FOUND - Set to true when SBL is found.
#  SBL_USE_FILE - CMake file to use SBL.
#

set(CURRENT_DIR )

if(SBL_WITH_CGAL)
 include(${SBL_CMAKE_DIR}/UseSBLWithCGAL.cmake)
endif()

 include(${SBL_CMAKE_DIR}/UseSBLWithBoost.cmake)
 include(${SBL_CMAKE_DIR}/UseSBLWithESBTL.cmake)

if(SBL_WITH_EIGEN)
 include(${SBL_CMAKE_DIR}/UseSBLWithEigen.cmake)
endif()

if(SBL_WITH_IPOPT)
 include(${SBL_CMAKE_DIR}/UseSBLWithIpopt.cmake)
endif()

if(SBL_WITH_BLN)
 include(${SBL_CMAKE_DIR}/UseSBLWithBLN.cmake)
endif()

#if it is the internal architecture, we add all includes
if(SBL_INTERNAL_ARCHITECTURE)
  #add includes of all packages in Core

  # list packages in Core
  file(GLOB SBL_CORE_CONFIGURED_PACKAGES RELATIVE "${SBL_DIR}/Core" "${SBL_DIR}/Core/*")
	       
  # include Core
  foreach(dir ${SBL_CORE_CONFIGURED_PACKAGES})
  if (EXISTS ${SBL_DIR}/Core/${dir}/include) 
    include_directories(${SBL_DIR}/Core/${dir}/include)
  endif()
  endforeach()
	       
  # list packages in Models
  file(GLOB SBL_MODELS_CONFIGURED_PACKAGES RELATIVE "${SBL_DIR}/Models" "${SBL_DIR}/Models/*")
	       
  # include Models
  foreach(dir ${SBL_MODELS_CONFIGURED_PACKAGES})
  if (EXISTS ${SBL_DIR}/Models/${dir}/include) 
    include_directories(${SBL_DIR}/Models/${dir}/include)
  endif()
  endforeach()
endif()


function(sbl_single_source_program arg)
    add_executable(${arg}.exe ${arg}.cpp) 
    target_link_libraries(${arg}.exe ${SBL_COMMON_LIBS}) 
    install(TARGETS ${arg}.exe DESTINATION "${CMAKE_INSTALL_PREFIX}/bin") 
endfunction()
