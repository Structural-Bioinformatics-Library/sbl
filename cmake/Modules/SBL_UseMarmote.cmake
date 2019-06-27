message(STATUS "Looking for Marmote library...")

find_package(Marmote)
find_package(MARMOTE)

if(Marmote_FOUND) 
  message(STATUS "Marmote library found: ${Marmote_INCLUDE_DIR}")
  include_directories(${Marmote_INCLUDE_DIR})
  link_directories(${Marmote_LIBRARIES_DIR})
  set(SBL_COMMON_LIBS ${SBL_COMMON_LIBS} gromacs)
  add_definitions("-DSBL_WITH_Marmote")
else()
  message(STATUS "Marmote library not found")
  set(SBL_WITH_Marmote OFF)
endif()

