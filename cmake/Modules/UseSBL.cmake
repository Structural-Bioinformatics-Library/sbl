#This modules tries to find SBL
# Once done this will define
#
#  SBL_FOUND - Set to true when SBL is found.
#  SBL_USE_FILE - CMake file to use SBL.
#

if(SBL_WITH_CGAL)
 include(UseSBLWithCGAL.cmake)
endif()

 include(UseSBLWithBoost.cmake)
 include(UseSBLWithESBTL.cmake)

if(SBL_WITH_EIGEN)
 include(UseSBLWithEigen.cmake)
endif()

if(SBL_WITH_IPOPT)
 include(UseSBLWithIpopt.cmake)
endif()

if(SBL_WITH_BLN)
 include(UseSBLWithBLN.cmake)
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
