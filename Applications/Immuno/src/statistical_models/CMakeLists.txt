# IF(DEFINED CMAKE_BUILD_TYPE)
#    SET(CMAKE_BUILD_TYPE ${CMAKE_BUILD_TYPE} CACHE STRING "Choose the type of build, options are: None(CMAKE_CXX_FLAGS or CMAKE_C_FLAGS used) Debug Release RelWithDebInfo MinSizeRel." FORCE)
# ELSE()                                      
#    message( FATAL_ERROR "Choose the type of build, options
#    are:-DCMAKE_BUILD_TYPE= None (CMAKE_CXX_FLAGS or CMAKE_C_FLAGS used) Debug Release RelWithDebInfo MinSizeRel. CMake will exit." )
# ENDIF()

project(src)

CMAKE_MINIMUM_REQUIRED(VERSION 2.6)

set(CMAKE_ALLOW_LOOSE_LOOP_CONSTRUCTS true)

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

#find_package(OpenMP)
#if (OPENMP_FOUND)
#    set (CMAKE_C_FLAGS "${CMAKE_C_FLAGS} ${OpenMP_C_FLAGS}")
#    set (CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} ${OpenMP_CXX_FLAGS}")
#endif()

   # Select flags.
   #SET(CMAKE_CXX_FLAGS "-Wall -fno-rtti")
   
   # SET(CMAKE_CXX_FLAGS "-W -Wall -frounding-math")
   #SET(CMAKE_CXX_FLAGS "-W -Wall -std=c++11")
   SET(CMAKE_CXX_FLAGS "-W -Wall")

   SET(CMAKE_CXX_FLAGS_RELWITHDEBINFO "-O2 -g ")
   SET(CMAKE_CXX_FLAGS_RELEASE "-O2 -DNDEBUG") ## -DNDEBUG is for removing asserts
   # std option
   SET(CMAKE_CXX_FLAGS_DEBUG  "-O0 -g -Wall -Wextra ")
   
  ## list of .C or .cpp files, to be passes to add_library  
  set(CFILES  Appli_manager.cpp Application_manager_blind.cpp Alphabet.cpp statmodel.cpp countset.cpp TreeAlphabet.cpp Parsing.cpp) #Debug.cpp
  ## set(CFILES ${CFILES} more_cfiles)
  #add_library (Base SHARED ${CFILES})
  add_library (Base STATIC ${CFILES})

  ## files containing a main 
  add_executable(blind.exe blind.cpp )
  add_executable(test.exe test.cpp )
  
  #set(LIBS boost_program_options mpfr) 

  target_link_libraries(blind.exe Base ${LIBS}   )
  target_link_libraries(test.exe Base ${LIBS}   )
#install(TARGETS src RUNTIME DESTINATION bin)
