# This files contains definitions needed to use SBL in a program.
# DO NOT EDIT THIS.
# This file is loaded by cmake via the command "find_package(SBL)"
#
# This file correspond to a possibly out-of-sources SBL configuration, thus the actual location
# must be given by the cmake variable or environment variable SBL_DIR. 

set(SBL_INTERNAL_ARCHITECTURE OFF)

set(SBL_FOUND TRUE)

if(EXISTS ${SBL_DIR}/UseSBL.cmake)
 set(SBL_CMAKE_DIR "${SBL_DIR}")
 set(SBL_USE_FILE "${SBL_CMAKE_DIR}/UseSBL.cmake")
else()
  if(EXISTS ${SBL_DIR}/cmake/Modules/UseSBL.cmake)
   set(SBL_CMAKE_DIR "${SBL_DIR}/cmake/Modules")
   set(SBL_USE_FILE "${SBL_CMAKE_DIR}/UseSBL.cmake")
  else()
    if(EXISTS ${SBL_DIR}/share/cmake/Modules/UseSBL.cmake)
     set(SBL_CMAKE_DIR "${SBL_DIR}/share/cmake/Modules")
     set(SBL_USE_FILE "${SBL_CMAKE_DIR}/UseSBL.cmake")
    endif()
  endif()
endif()
