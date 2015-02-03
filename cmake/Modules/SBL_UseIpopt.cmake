message(STATUS "Looking for Ipopt library...")

find_package(Ipopt)

  #Ipopt
    if(Ipopt_FOUND)
      message(STATUS "Using Ipopt at ${Ipopt_LIBRARIES_DIR}")
      include_directories($ENV{IPOPT_ROOT}/include)
      link_directories($ENV{IPOPT_ROOT}/lib)
      set(SBL_COMMON_LIBS ${SBL_COMMON_LIBS} ipopt dl lapack blas m)
    else()
       message(STATUS "This program requires the Ipopt library, and will not be compiled.")
      set(SBL_WITH_IPOPT OFF)
    endif()

  #HSL
    if(NOT EXISTS $ENV{COINHSL_DIR})
       message(STATUS "This program requires the coin hsl library, and will not be compiled.")
      set(SBL_WITH_IPOPT OFF)
    else()
      message(STATUS "Using coin hsl at $ENV{COINHSL_DIR}")
      include_directories($ENV{COINHSL_DIR}/include)
      link_directories($ENV{COINHSL_DIR}/lib)
      set(SBL_COMMON_LIBS ${SBL_COMMON_LIBS} coinhsl)
    endif()
