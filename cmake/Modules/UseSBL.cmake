#This modules tries to find SBL
# Once done this will define
#
#  SBL_FOUND - Set to true when SBL is found.
#  SBL_USE_FILE - CMake file to use SBL.
#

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

  # Third party libraries to be used
  #ESBTL
  file(GLOB ESBTL_PACKAGE RELATIVE "${SBL_DIR}/Third_party_libraries/ESBTL" "${SBL_DIR}/Third_party_libraries/ESBTL/*")
  foreach(dir ${ESBTL_PACKAGE})
  if (EXISTS ${SBL_DIR}/Third_party_libraries/ESBTL/${dir}/include) 
    include_directories(${SBL_DIR}/Third_party_libraries/ESBTL/${dir}/include)
  endif()
  endforeach()

  #BLN
  if(SBL_WITH_BLN)
    if(NOT EXISTS ${BLN_DIR})
       set(BLN_DIR ${SBL_DIR}/Third_party_libraries/BLN)
    endif()
    find_package(BLN)
    if(BLN_FOUND)
      include( ${BLN_USE_FILE} )
      message(STATUS "Building BLN within SBL")
      set(SBL_COMMON_LIBS ${SBL_COMMON_LIBS} BLN)
    else()
      message(STATUS "This program requires the BLN library, and will not be compiled.")
      set(SBL_WITH_BLN OFF)
    endif()
  endif()

  #Ipopt
  if(SBL_WITH_IPOPT)
    if(NOT EXISTS $ENV{IPOPT_ROOT})
       message(STATUS "This program requires the Ipopt library, and will not be compiled.")
      set(SBL_WITH_IPOPT OFF)
    else()
      message(STATUS "Using Ipopt at $ENV{IPOPT_ROOT}")
      include_directories($ENV{IPOPT_ROOT}/include)
      link_directories($ENV{IPOPT_ROOT}/lib)
      set(SBL_COMMON_LIBS ${SBL_COMMON_LIBS} ipopt dl coinhsl lapack blas m)
    endif()
  endif()

#if not, two cases: SBL is installed or not
else()
  if(EXISTS ${SBL_DIR}/cmake/modules/UseSBL.cmake)
    include_directories(${SBL_DIR}/include)
  else()
   if(EXISTS $ENV{SBL_DIR})
    include_directories($ENV{SBL_DIR}/include)
   endif()
  endif()
endif()

# set common libs of executables that may be static
if(BUILD_STATIC_SBL)
  message(STATUS "Building static applications in SBL")
  set(CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} -static")
  set(SBL_COMMON_LIBS ${SBL_COMMON_LIBS} boost_program_options boost_serialization pthread)
else()
  set(SBL_COMMON_LIBS ${SBL_COMMON_LIBS} boost_program_options boost_serialization)

endif()