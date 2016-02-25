project( application_skeleton )

CMAKE_MINIMUM_REQUIRED(VERSION 2.6)

set(CMAKE_ALLOW_LOOSE_LOOP_CONSTRUCTS true)
set (CMAKE_BUILD_TYPE Debug) 
#set (CMAKE_BUILD_TYPE Release) 

 
# advanced; for backward compatibility
#if ( COMMAND cmake_policy )
#  cmake_policy( SET CMP0003 NEW )  
#endif()
 

find_package(OpenMP)
find_package(CGAL)
find_package(ABSSS)
find_package(ABSSSA)

if ( CGAL_FOUND AND ABSSS_FOUND AND ABSSSA_FOUND)

  include( ${CGAL_USE_FILE} )
  include( ${ABSSS_USE_FILE} )
  include( ${ABSSSA_USE_FILE} )

  if(WITH_STATIC_APPLICATIONS)
    set(CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} -static")
  endif()


if(OPENMP_FOUND)
    set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} ${OpenMP_C_FLAGS}")
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} ${OpenMP_CXX_FLAGS}")
    set(CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} ${OpenMP_EXE_LINKER_FLAGS}")
endif()

#ADD THE ENVIRONNEMENT VARIABLE
#  include_directories(BEFORE $ENV{CPP_INCLUDE_PATH} ./)	
  include_directories($ENV{XDRFILE_INCLUDE_PATH} ./)

  include_directories(../Union_find/include ./)

  include_directories( $ENV{ESBTL_INCLUDE} )
  include_directories( $ENV{RNA_INCLUDE} )

  # CGVOl and stuff; triggered by the bbox used for Betti numbers
  include_directories( $ENV{ABS_SOFT_COMMON_INCLUDE_COPY} )
  include_directories( $ENV{ABS_SOFT_COMMON_INCLUDE_COPY}/CGVOL )
  
  #crlibm stuff, crlibm-1.0beta3	
  include_directories( $ENV{CRLIBM_DIR})
  link_directories($ENV{CRLIBM_DIR})

  # xfc: DEV_INCLUDE -> INCLUDE_DEV
  include_directories( $ENV{ABS_SOFT_COMMON_INCLUDE_DEV} .)
  include_directories( $ENV{ABS_SOFT_SUITE}/include .)

  include_directories( /usr/include )

  #Barriers for neighbors of rna
  include_directories( $ENV{BARRIERS_INCLUDE} )
  #K shortest paths sw
  include_directories( $ENV{KSP_INCLUDE})
  set(KSP_CPP $ENV{KSP_INCLUDE}/Graph.cpp $ENV{KSP_INCLUDE}/DijkstraShortestPathAlg.cpp $ENV{KSP_INCLUDE}/YenTopKShortestPathsAlg.cpp)
  include_directories( ../KNN_for_metric_space/include )

  ## include directories for ANN
  include_directories( $ENV{ANN_DIR}/include )
  link_directories(  $ENV{ANN_DIR}/lib )

  ## include Situs 
  #include_directories($ENV{SITUS_SRC_DIR})
  #include_directories($ENV{SITUS}$)

  #set(SITUS_CPP_FILES  $ENV{SITUS_SRC_DIR}/lib_vio.c  $ENV{SITUS_SRC_DIR}/lib_std.c  $ENV{SITUS_SRC_DIR}/lib_std.c  $ENV{SITUS_SRC_DIR}/lib_vwk.c   $ENV{SITUS_SRC_DIR}/lib_err.c   $ENV{SITUS_SRC_DIR}/lib_vec.c)
  #add_library(Situs STATIC ${SITUS_CPP_FILES})

		  
  ## include dirs for Eigen
  include_directories( $ENV{EIGEN} )
    		  
 # add_library (Base STATIC ${CFILES} ${KSP_CPP})

  ##Create external libraries used in some applications here
  ##########################################
  
  add_library(RnaLib STATIC $ENV{RNA_LIB}/utils.c)
  link_directories($ENV{RNA_LIB})
  target_link_libraries(RnaLib $ENV{RNA_LIB}/libRNA.a)

  add_library (BarriersLib STATIC $ENV{BARRIERS_INCLUDE}/ringlist.c $ENV{BARRIERS_INCLUDE}/stapel.c)


  ## files containing a main 
  add_executable(saMSDiag-grid-dD.exe saMSDiag-grid-dD.cpp)
  add_executable(saMSDiag-BLN-range.exe saMSDiag-BLN-range.cpp)
  add_executable(saMSDiag-BLN-k.exe saMSDiag-BLN-k.cpp)
  add_executable(saMSDiag-optimization-ANN-k.exe saMSDiag-optimization-ANN-k.cpp)
  add_executable(saMSDiag-optimization-LAESA-k.exe saMSDiag-optimization-LAESA-k.cpp)

  add_executable(saMSDiag-RNA-k.exe saMSDiag-RNA-k.cpp)
  
#Depending on boost version, we have to add boost_system or not   
if(WITH_STATIC_APPLICATIONS)
 set(LIBS boost_program_options boost_regex boost_serialization boost_filesystem boost_system pthread)
else()
 set(LIBS boost_program_options boost_regex boost_serialization boost_filesystem boost_system)
endif()


  target_link_libraries(saMSDiag-grid-dD.exe ${LIBS})
  target_link_libraries(saMSDiag-optimization-LAESA-k.exe ${LIBS})
  target_link_libraries(saMSDiag-optimization-ANN-k.exe ${LIBS} ANN)
  target_link_libraries(saMSDiag-BLN-k.exe ${LIBS})
  target_link_libraries(saMSDiag-BLN-range.exe ${LIBS})
  target_link_libraries(saMSDiag-RNA-k.exe ${LIBS} RnaLib BarriersLib)

# target_link_libraries(blind.exe  ${LIBS})
  #ADD THE ENVIRONNEMENT VARIABLE	
 # target_link_libraries(saMSDiag-grid-dD.exe $ENV{XDRFILE_LIBRARY_PATH})

  
else()
    message(STATUS "This program requires the CGAL library, and will not be compiled.")
endif()

