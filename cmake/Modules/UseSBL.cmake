cmake_policy(SET CMP0011 NEW)
cmake_policy(SET CMP0012 NEW)
cmake_policy(SET CMP0054 NEW)

#If Win32, forbids the use of some packages(like Hierarchical Serialization)
if("${WIN32}" OR "${WIN64}")
    add_definitions(-DWINDOWS_PLATFORM)
    set(CMAKE_CXX_FLAGS "/EHsc")
endif()

# List of options
#add_compile_options(-Wall -Wextra -pedantic -Werror)
#add_compile_options(-Wall -Werror)

#set (CMAKE_CXX_STANDARD 11)

#set the version number to add to all applications
if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/VERSION) 
   file (STRINGS ${CMAKE_CURRENT_SOURCE_DIR}/VERSION SBL_VERSION)
else()
   set(SBL_VERSION "2.1.0")
endif()
string(REPLACE "." ";" SBL_VERSION_LIST ${SBL_VERSION})
list(GET SBL_VERSION_LIST 0 SBL_VERSION_MAJOR)
add_definitions(-DSBL_VERSION_MAJOR=${SBL_VERSION_MAJOR})
list(GET SBL_VERSION_LIST 1 SBL_VERSION_MINOR)
add_definitions(-DSBL_VERSION_MINOR=${SBL_VERSION_MINOR})
list(GET SBL_VERSION_LIST 2 SBL_VERSION_PATCH)
add_definitions(-DSBL_VERSION_PATCH=${SBL_VERSION_PATCH})

if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()
message(STATUS "Building in ${CMAKE_BUILD_TYPE} mode...")

include_directories("${PROJECT_BINARY_DIR}")

include(${SBL_CMAKE_DIR}/SBL_UseLibraries.cmake)
include(${SBL_CMAKE_DIR}/SBL_UseOptionalLibraries.cmake)
include(${SBL_CMAKE_DIR}/SBL_UseCore.cmake)
include(${SBL_CMAKE_DIR}/SBL_UseModels.cmake)
include(${SBL_CMAKE_DIR}/SBL_CreateSBLProgram.cmake)

if(BUILD_STATIC_SBL)
  message(STATUS "Building STATIC executables...")
  if(${CMAKE_SYSTEM_NAME} MATCHES "Darwin")
    message(STATUS "Building as most as possible STATIC executables...")
  else()
    if("${WIN32}" OR "${WIN64}")
      message(STATUS "Building as most as possible STATIC executables...")
      set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} /bigobj")
    else()
      set(CMAKE_FIND_LIBRARY_SUFFIXES ".a")
      if(CMAKE_EXE_LINKER_FLAGS)
	set(CMAKE_EXE_LINKER_FLAGS "-static ${CMAKE_EXE_LINKER_FLAGS}")
      else()
        set(CMAKE_EXE_LINKER_FLAGS "-static")
      endif()
    endif()
  endif()
endif()


if(NOT "${WIN32}" AND NOT "${WIN64}" AND NOT ${CMAKE_SYSTEM_NAME} MATCHES "Darwin")
  set(SBL_COMMON_LIBS ${SBL_COMMON_LIBS} pthread)
endif()

if("${CMAKE_BUILD_TYPE}" STREQUAL "Debug")
#Traits class defines types that are not used locally, so we desactive these warnings
#In the CGAL mesher, there are unused variables ?
#add_definitions(-Wall -Wno-unused-local-typedefs -Wno-unused-variable)
add_definitions(-Wall -Wno-unused-local-typedefs)
endif()

if(SBL_OPENMP)
  message(STATUS "Using OpenMP...")
  find_package(OpenMP)
  if(OPENMP_FOUND)
    set(CMAKE_EXE_LINKER_FLAGS " ${CMAKE_EXE_LINKER_FLAGS} ${OpenMP_CXX_FLAGS}")
    add_definitions(-DSBL_OPENMP)
  else()
    message(STATUS "OpenMP not found !")
  endif()
endif()

if(SBL_PROFILING)
  set(CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} -pg")  
  add_definitions(-pg -g)
endif()


if(SBL_MISSING_DEPENDENCIES)
  message(STATUS "WARNING !!! The following libraries are missing and some of the executables will not be compiled : ${SBL_MISSING_DEPENDENCIES}")
  set(CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} -pg")  
  add_definitions(-pg -g)
endif()
