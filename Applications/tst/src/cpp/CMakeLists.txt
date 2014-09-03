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


project( application_skeleton )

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

##############################################################################################3
#RInside
########


set (VERBOSE 1)

set(NUM_TRUNC_CHARS 2)

set (RPATH "R")
set (RSCRIPT_PATH "Rscript")

if (CMAKE_HOST_WIN32)
    execute_process(COMMAND ${RSCRIPT_PATH} -e "cat(.Platform$r_arch)"
                    OUTPUT_VARIABLE R_ARCH)
                
        execute_process(COMMAND ${RPATH} --arch ${R_ARCH} RHOME
                    OUTPUT_VARIABLE R_HOME)
        
    string(REPLACE "\\" "/" R_HOME ${R_HOME})   
        
        set (RPATH ${R_HOME}/bin/R)
endif()

set (RCPPFLAGS_CMD " ${RPATH} " " CMD " " config " " --cppflags ") 

execute_process(COMMAND ${RPATH} CMD config --cppflags
                OUTPUT_VARIABLE RCPPFLAGS)
                                
if (CMAKE_HOST_WIN32)                                   
        if (${RCPPFLAGS} MATCHES "[-][I]([^ ;])+")
            set (RCPPFLAGS ${CMAKE_MATCH_0})
    endif()
endif()

string(SUBSTRING ${RCPPFLAGS} ${NUM_TRUNC_CHARS} -1 RCPPFLAGS)
include_directories(${RCPPFLAGS})

execute_process(COMMAND ${RPATH} CMD config --ldflags
                OUTPUT_VARIABLE RLDFLAGS)
string(LENGTH ${RLDFLAGS} RLDFLAGS_LEN)

if (${RLDFLAGS} MATCHES "[-][L]([^ ;])+")
    string(SUBSTRING ${CMAKE_MATCH_0} ${NUM_TRUNC_CHARS} -1 RLDFLAGS_L)
    string(STRIP ${RLDFLAGS_L} RLDFLAGS_L )
    link_directories(${RLDFLAGS_L} )
endif()

if (${RLDFLAGS} MATCHES "[-][l]([^;])+")
    string(SUBSTRING ${CMAKE_MATCH_0} ${NUM_TRUNC_CHARS} -1 RLDFLAGS_l)
    string(STRIP ${RLDFLAGS_l} RLDFLAGS_l )
endif()

execute_process(COMMAND ${RSCRIPT_PATH} -e "Rcpp:::CxxFlags()"
                OUTPUT_VARIABLE RCPPINCL)
string(SUBSTRING ${RCPPINCL} ${NUM_TRUNC_CHARS} -1 RCPPINCL)
include_directories(${RCPPINCL})

execute_process(COMMAND ${RSCRIPT_PATH} -e "Rcpp:::LdFlags()"
                OUTPUT_VARIABLE RCPPLIBS)

execute_process(COMMAND ${RSCRIPT_PATH} -e "RInside:::CxxFlags()"
                OUTPUT_VARIABLE RINSIDEINCL)
string(SUBSTRING ${RINSIDEINCL} ${NUM_TRUNC_CHARS} -1 RINSIDEINCL)
include_directories(${RINSIDEINCL})

execute_process(COMMAND ${RSCRIPT_PATH} -e "RInside:::LdFlags()"
                OUTPUT_VARIABLE RINSIDELIBS)

if (CMAKE_HOST_WIN32)
    string(LENGTH "libRcpp.a" lenRcppName)
    string(LENGTH ${RCPPLIBS} lenRcppFQName)
        
    math(EXPR RLibPathLen ${lenRcppFQName}-${lenRcppName}-1)
    string(SUBSTRING ${RCPPLIBS} 0 ${RLibPathLen} RCPPLIBS_L)
    link_directories(${RCPPLIBS_L})
        
    math(EXPR RLibPathLen ${RLibPathLen}+1)
    string(SUBSTRING ${RCPPLIBS} ${RLibPathLen} -1 RCPPLIBS_l)
        
        #Remove the quotes
    string(SUBSTRING ${RINSIDELIBS} 1 -1 RINSIDELIBS)
    string(LENGTH ${RINSIDELIBS} lenRInsideFQNameLen)
    math(EXPR lenRInsideFQNameLen ${lenRInsideFQNameLen}-1)
    string(SUBSTRING ${RINSIDELIBS} 0 ${lenRInsideFQNameLen} RINSIDELIBS)

    string(LENGTH "libRInside.a" lenRInsideName)
    string(LENGTH ${RINSIDELIBS} lenRInsideFQName)

    math(EXPR RLibPathLen ${lenRInsideFQName}-${lenRInsideName}-1)
    string(SUBSTRING ${RINSIDELIBS} 0 ${RLibPathLen} RINSIDELIBS_L)

    math(EXPR RLibPathLen ${RLibPathLen}+1)
    string(SUBSTRING ${RINSIDELIBS} ${RLibPathLen} -1 RINSIDELIBS_l)

    link_directories(${RINSIDELIBS_L})
else()  
    if (${RCPPLIBS} MATCHES "[-][L]([^ ;])+")
        string(SUBSTRING ${CMAKE_MATCH_0} ${NUM_TRUNC_CHARS} -1 RCPPLIBS_L)
        link_directories(${RCPPLIBS_L} )
    endif()

    if (${RCPPLIBS} MATCHES "[-][l][R]([^;])+")
        string(SUBSTRING ${CMAKE_MATCH_0} ${NUM_TRUNC_CHARS} -1 RCPPLIBS_l)
    endif()

    if (${RINSIDELIBS} MATCHES "[-][L]([^ ;])+")
        string(SUBSTRING ${CMAKE_MATCH_0} ${NUM_TRUNC_CHARS} -1 RINSIDELIBS_L)
        link_directories(${RINSIDELIBS_L})
    endif()

    if (${RINSIDELIBS} MATCHES "[-][l][R]([^;])+")
        string(SUBSTRING ${CMAKE_MATCH_0} ${NUM_TRUNC_CHARS} -1 RINSIDELIBS_l)
    endif()
endif()

execute_process(COMMAND ${RPATH} CMD config CXXFLAGS
                OUTPUT_VARIABLE RCXXFLAGS)

execute_process(COMMAND ${RPATH} CMD config BLAS_LIBS
                OUTPUT_VARIABLE RBLAS)

execute_process(COMMAND ${RPATH} CMD config LAPACK_LIBS
                OUTPUT_VARIABLE RLAPACK)


# cmake_minimum_required(VERSION 2.8.4) 
# 
# set (VERBOSE 1)
# 
# execute_process(COMMAND R RHOME
#                 OUTPUT_VARIABLE R_HOME)
# 
# set(NUM_TRUNC_CHARS 2)
# 
# execute_process(COMMAND R CMD config --cppflags
#                 OUTPUT_VARIABLE RCPPFLAGS)
# 
# if (CMAKE_HOST_WIN32)
#     if (${RCPPFLAGS} MATCHES "[-][I]([^ ;])+")
# 	set (RCPPFLAGS ${CMAKE_MATCH_0})
#     endif()
# endif()
# 
# string(SUBSTRING ${RCPPFLAGS} ${NUM_TRUNC_CHARS} -1 RCPPFLAGS)
# include_directories(${RCPPFLAGS})
# 
# execute_process(COMMAND R CMD config --ldflags
#                 OUTPUT_VARIABLE RLDFLAGS)
# string(LENGTH ${RLDFLAGS} RLDFLAGS_LEN)
# 
# if (${RLDFLAGS} MATCHES "[-][L]([^ ;])+")
#     string(SUBSTRING ${CMAKE_MATCH_0} ${NUM_TRUNC_CHARS} -1 RLDFLAGS_L)
#     string(STRIP ${RLDFLAGS_L} RLDFLAGS_L )
#     link_directories(${RLDFLAGS_L} )
# endif()
# 
# if (${RLDFLAGS} MATCHES "[-][l]([^;])+")
#     string(SUBSTRING ${CMAKE_MATCH_0} ${NUM_TRUNC_CHARS} -1 RLDFLAGS_l)
#     string(STRIP ${RLDFLAGS_l} RLDFLAGS_l )
# endif()
# 
# execute_process(COMMAND Rscript -e "Rcpp:::CxxFlags()"
#                 OUTPUT_VARIABLE RCPPINCL)
# string(SUBSTRING ${RCPPINCL} ${NUM_TRUNC_CHARS} -1 RCPPINCL)
# include_directories(${RCPPINCL})
# 
# execute_process(COMMAND Rscript -e "Rcpp:::LdFlags()"
#                 OUTPUT_VARIABLE RCPPLIBS)
# 
# execute_process(COMMAND Rscript -e "RInside:::CxxFlags()"
#                 OUTPUT_VARIABLE RINSIDEINCL)
# string(SUBSTRING ${RINSIDEINCL} ${NUM_TRUNC_CHARS} -1 RINSIDEINCL)
# message(RINSIDE: ${RINSIDEINCL})
# include_directories(${RINSIDEINCL})
# 
# execute_process(COMMAND Rscript -e "RInside:::LdFlags()"
#                 OUTPUT_VARIABLE RINSIDELIBS)
# 
# if (CMAKE_HOST_WIN32)
#     string(LENGTH "libRcpp.a" lenRcppName)
#     string(LENGTH ${RCPPLIBS} lenRcppFQName)
# 	
#     math(EXPR RLibPathLen ${lenRcppFQName}-${lenRcppName}-1)
#     string(SUBSTRING ${RCPPLIBS} 0 ${RLibPathLen} RCPPLIBS_L)
#     link_directories(${RCPPLIBS_L})
# 	
#     math(EXPR RLibPathLen ${RLibPathLen}+1)
#     string(SUBSTRING ${RCPPLIBS} ${RLibPathLen} -1 RCPPLIBS_l)
# 	
# 	#Remove the quotes
#     string(SUBSTRING ${RINSIDELIBS} 1 -1 RINSIDELIBS)
#     string(LENGTH ${RINSIDELIBS} lenRInsideFQNameLen)
#     math(EXPR lenRInsideFQNameLen ${lenRInsideFQNameLen}-1)
#     string(SUBSTRING ${RINSIDELIBS} 0 ${lenRInsideFQNameLen} RINSIDELIBS)
# 
#     string(LENGTH "libRInside.a" lenRInsideName)
#     string(LENGTH ${RINSIDELIBS} lenRInsideFQName)
# 
#     math(EXPR RLibPathLen ${lenRInsideFQName}-${lenRInsideName}-1)
#     string(SUBSTRING ${RINSIDELIBS} 0 ${RLibPathLen} RINSIDELIBS_L)
# 
#     math(EXPR RLibPathLen ${RLibPathLen}+1)
#     string(SUBSTRING ${RINSIDELIBS} ${RLibPathLen} -1 RINSIDELIBS_l)
# 
#     link_directories(${RINSIDELIBS_L})
# else()	
#     if (${RCPPLIBS} MATCHES "[-][L]([^ ;])+")
#         string(SUBSTRING ${CMAKE_MATCH_0} ${NUM_TRUNC_CHARS} -1 RCPPLIBS_L)
#         link_directories(${RCPPLIBS_L} )
#     endif()
# 
#     if (${RCPPLIBS} MATCHES "[-][l][R]([^;])+")
#         string(SUBSTRING ${CMAKE_MATCH_0} ${NUM_TRUNC_CHARS} -1 RCPPLIBS_l)
#     endif()
# 
#     if (${RINSIDELIBS} MATCHES "[-][L]([^ ;])+")
#         string(SUBSTRING ${CMAKE_MATCH_0} ${NUM_TRUNC_CHARS} -1 RINSIDELIBS_L)
#         link_directories(${RINSIDELIBS_L})
#     endif()
# 
#     if (${RINSIDELIBS} MATCHES "[-][l][R]([^;])+")
#         string(SUBSTRING ${CMAKE_MATCH_0} ${NUM_TRUNC_CHARS} -1 RINSIDELIBS_l)
#     endif()
# endif()
# 
# execute_process(COMMAND R CMD config CXXFLAGS
#                 OUTPUT_VARIABLE RCXXFLAGS)
# 
# execute_process(COMMAND R CMD config BLAS_LIBS
#                 OUTPUT_VARIABLE RBLAS)
# 
# execute_process(COMMAND R CMD config LAPACK_LIBS
#                 OUTPUT_VARIABLE RLAPACK)

################################################################################################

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
 
include_directories ( "diameter/diameter-0.01" "mpreal")# "RInside/include" "Rcpp/include" "R/include")
#include_directories ( "../../../../ABS-core/Spatial_search/include")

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
#LabeledKNN.cpp
  set(CFILES  Application_manager_blind.cpp RPInterface.cpp diameter/diameter-0.01/exact-diam.c diameter/diameter-0.01/apprx-diam.c diameter/diameter-0.01/peled-like.c diameter/diameter-0.01/alloc.c diameter/diameter-0.01/pick.c diameter/diameter-0.01/rand.c diameter/diameter-0.01/util.c) #Debug.cpp
  ## set(CFILES ${CFILES} more_cfiles)
  #add_library (Base SHARED ${CFILES})
  add_library (Base STATIC ${CFILES})

  ## files containing a main 
  add_executable(blind.exe blind.cpp )


  set(LIBS boost_program_options boost_regex boost_serialization
  boost_filesystem boost_system boost_timer) # mpfr gmp)

#  target_link_libraries(Base /usr/local/gmp-mpfr/lib/libgmp.a)

   target_link_libraries(Base ${RLDFLAGS_l})
   target_link_libraries(Base ${BLAS_LIBS})
   target_link_libraries(Base ${LAPACK_LIBS})
   target_link_libraries(Base ${RINSIDELIBS_l})
   target_link_libraries(Base ${RCPPLIBS_l})

  target_link_libraries(blind.exe Base ${LIBS}   )
  
else()
    message(STATUS "This program requires the CGAL library, and will not be compiled.")
endif()



