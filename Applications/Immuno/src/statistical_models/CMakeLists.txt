project(src)
CMAKE_MINIMUM_REQUIRED(VERSION 2.6)

set (CMAKE_BUILD_TYPE Debug)
# set (CMAKE_BUILD_TYPE Release)

set(CMAKE_ALLOW_LOOSE_LOOP_CONSTRUCTS true)
set(CMAKE_CXX_FLAGS_RELEASE "${CMAKE_CXX_FLAGS} -O3")
set (CMAKE_CXX_FLAGS_DEBUG "${CMAKE_CXX_FLAGS} -pg")

# for parallel processing
#find_package(OpenMP)
#if (OPENMP_FOUND)
#  message("-- *** OPENMP FOUND ***")
#  set (CMAKE_C_FLAGS "${CMAKE_C_FLAGS} ${OpenMP_C_FLAGS}")
#  set (CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} ${OpenMP_CXX_FLAGS}")
#endif()

find_package(SBL)
if (SBL_FOUND)

  include(${SBL_USE_FILE}) 

  set(AFILES Alphabet.cpp Application_manager_blind.cpp countset.cpp cxtbitstring.cpp gbitset.cpp hash4.cpp individual.cpp random48.cpp statmodel.cpp TreeAlphabet.cpp)
  set(SFILES Appli_manager.cpp)
  #set(SPFILES Appli_manager_parallel.cpp)
  set(CFILES Parsing.cpp)

  add_library (ABase STATIC ${AFILES})
  add_library (SBase STATIC ${SFILES})
  #add_library (SPBase STATIC ${SPFILES})
  add_library (CBase STATIC ${CFILES})

  ## files containing a main 
  add_executable(blind.exe blind.cpp)
  add_executable(test.exe test.cpp)
  #add_executable(test_parallel.exe test_parallel.cpp)
  
  set(LIBS boost_program_options mpfr boost_serialization boost_timer boost_system) 

  target_link_libraries(blind.exe ABase CBase ${LIBS})
  target_link_libraries(test.exe SBase CBase ${LIBS})
  # target_link_libraries(test_parallel.exe SPBase CBase ${LIBS})

endif()