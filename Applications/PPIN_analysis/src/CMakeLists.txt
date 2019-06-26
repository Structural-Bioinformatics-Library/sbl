project( application_skeleton )

CMAKE_MINIMUM_REQUIRED(VERSION 2.6)
#SET(CMAKE_CXX_COMPILER /usr/bin/clang)
#SET(CMAKE_CXX_COMPILER /usr/bin/gcc)
#SET ( CMAKE_CXX_FLAGS "-H" )

set(CMAKE_ALLOW_LOOSE_LOOP_CONSTRUCTS true)
set (CMAKE_BUILD_TYPE Debug) 

 
# advanced; for backward compatibility
#if ( COMMAND cmake_policy )
#  cmake_policy( SET CMP0003 NEW )  
#endif()
 


  set(CFILES Application_manager_Markov_transition_matrix_blind.cpp Application_manager_hit_vectors_blind.cpp)
  add_library (Base STATIC ${CFILES})
  
  add_executable(sbl-ppin-gen-Markov-transition-matrix.exe  sbl-ppin-gen-Markov-transition-matrix.cpp)
  add_executable(sbl-ppin-gen-hit-vectors.exe   sbl-ppin-gen-hit-vectors.cpp)
  
  set(LIBS boost_program_options boost_regex)

  target_link_libraries(sbl-ppin-gen-Markov-transition-matrix.exe Base ${LIBS})

