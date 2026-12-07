cmake_minimum_required(VERSION 3.16)
project(Hamiltonian_Monte_Carlo)

set(SBL_USE_LIBS CGAL Boost MPFR GMP)
set(SBL_USE_OPT_LIBS IRRAM) # needed by sbl-HMC-polytope-sampler
find_package(SBL)

if(SBL_FOUND)
  include(${SBL_USE_FILE})

  if(NOT SBL_MISSING_DEPENDENCIES)
    if(IRRAM_FOUND)
      create_sbl_application(sbl-HMC-polytope-sampler)
    else()
      message(STATUS "sbl-HMC-polytope-sampler not built: it needs iRRAM (environment variable IRRAM_DIR)")
    endif()
  endif()
endif()
