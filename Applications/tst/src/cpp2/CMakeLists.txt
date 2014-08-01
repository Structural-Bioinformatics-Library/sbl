#
# If the user specifies -DCMAKE_BUILD_TYPE on the command line, take theirdefinition
# and dump it in the cache along with proper documentation, otherwise
# set CMAKE_BUILD_TYPE
# to Debug prior to calling PROJECT()
#


IF(DEFINED CMAKE_BUILD_TYPE)
   SET(CMAKE_BUILD_TYPE ${CMAKE_BUILD_TYPE} CACHE STRING "Choose the type of build, options are: None(CMAKE_CXX_FLAGS or CMAKE_C_FLAGS used) Debug Release RelWithDebInfo MinSizeRel." FORCE)
ELSE() 					    
   message( FATAL_ERROR "Choose the type of build, options
   are:-DCMAKE_BUILD_TYPE= None (CMAKE_CXX_FLAGS or CMAKE_C_FLAGS used) Debug Release RelWithDebInfo MinSizeRel. CMake will exit." )
ENDIF()


project( tst )

CMAKE_MINIMUM_REQUIRED(VERSION 2.6)

set(CMAKE_ALLOW_LOOSE_LOOP_CONSTRUCTS true)

#set (CMAKE_BUILD_TYPE Debug) 

SET(ENV{CGAL_DIR} "$ENV{CGAL_DIR_BASE}${CMAKE_BUILD_TYPE}" )

message(CGAL_DIR: $ENV{CGAL_DIR})


# advanced; for backward compatibility
#if ( COMMAND cmake_policy )
#  cmake_policy( SET CMP0003 NEW )  
#endif()
#option(CGAL_DISABLE_ROUNDING_MATH_CHECK "Disable rounding math check in CGAL. This permits Valgrind to run." ON)
 
 
#message($ENV{BOOST_ROOT})
#message($ENV{BOOST_INCLUDEDIR})
#message($ENV{BOOST_LIBRARYDIR})

message($ENV{LD_LIBRARY_PATH})

set(BOOST_ROOT $ENV{BOOST_ROOT})
set(Boost_INCLUDE_DIR $ENV{BOOST_INCLUDEDIR})
set(Boost_LIBRARY_DIRS $ENV{BOOST_LIBRARYDIR})


#this is necessary to make it work with kdevelop, otherwise it uses the standard include directory for boost
# http://stackoverflow.com/questions/3808775/cmake-doesnt-find-boost
FIND_PACKAGE(Boost)
IF (Boost_FOUND)
    INCLUDE_DIRECTORIES(${Boost_INCLUDE_DIR})
    LINK_DIRECTORIES(${Boost_LIBRARY_DIRS})

    ADD_DEFINITIONS( "-DHAS_BOOST" )
else()
    message(STATUS "This program requires the BOOST library, and will not be compiled.")
    return()
endif()
 
  
#set(CMAKE_EXE_LINKER_FLAGS ${CMAKE_EXE_LINKER_FLAGS} -static)

include_directories("~/PACKAGES/INSTALL/x86_64/dlib-18.9")

find_package(SBL)

find_package(CGAL)
 
if ( CGAL_FOUND AND SBL_FOUND )
   # Select flags.
   #SET(CMAKE_CXX_FLAGS "-Wall -fno-rtti")
   
   SET(CMAKE_CXX_FLAGS "-Wall -frounding-math")

   SET(CMAKE_CXX_FLAGS_RELWITHDEBINFO "-O2 -g ")
   SET(CMAKE_CXX_FLAGS_RELEASE "-O2 -DNDEBUG") ## -DNDEBUG is for removing asserts
   # std option
   SET(CMAKE_CXX_FLAGS_DEBUG  "-O0 -g ")

  # include_directories( $ENV{ESBTL_INCLUDE} )

  include( ${CGAL_USE_FILE} )
  
  include( ${SBL_USE_FILE} )
  # uncomment the following line to profile
  # SET(CMAKE_CXX_FLAGS_DEBUG "-pg -g" CACHE STRING "Debug options." FORCE)
    
  message(${CGAL_USE_FILE} )

  ## list of .C or .cpp files, to be passes to add_library  

  set(CFILES  Application_manager_blind.cpp ) 
  ## set(CFILES ${CFILES} more_cfiles)
  #add_library (Base SHARED ${CFILES})
  add_library (Base STATIC ${CFILES})

  ## files containing a main 
  add_executable(blind.exe blind.cpp )


  set(LIBS boost_program_options boost_regex boost_serialization
  boost_filesystem boost_system boost_timer) 


  target_link_libraries(blind.exe Base ${LIBS}   )
  
else()
    message(STATUS "This program requires the CGAL library, and will not be compiled.")
    message(STATUS "This program requires the SBL library, and will not be compiled.")
endif()



