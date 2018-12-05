message(STATUS "Looking for Gromacs library...")

find_package(Gromacs)

if(GROMACS_FOUND) 
  message(STATUS "Gromacs library found: ${GROMACS_INCLUDE_DIR}")
  include_directories(${GROMACS_INCLUDE_DIR})
  link_directories(${GROMACS_LIBRARIES_DIR})
  set(SBL_COMMON_LIBS ${SBL_COMMON_LIBS} gromacs)
 # set(SBL_COMMON_LIBS ${SBL_COMMON_LIBS} gmx)
  add_definitions("-DSBL_WITH_GROMACS")
else()
  set(SBL_WITH_Gromacs OFF)
endif()

