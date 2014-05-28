
project(src)
CMAKE_MINIMUM_REQUIRED(VERSION 2.6)

set(CMAKE_ALLOW_LOOSE_LOOP_CONSTRUCTS true)
set (CMAKE_BUILD_TYPE Debug) 


find_package(SBL)
if (SBL_FOUND)

  include(${SBL_USE_FILE}) 

  set(CFILES  Appli_manager.cpp Application_manager_blind.cpp Alphabet.cpp statmodel.cpp countset.cpp TreeAlphabet.cpp Parsing.cpp)

  add_library (Base STATIC ${CFILES})

  ## files containing a main 
  add_executable(blind.exe blind.cpp )
  add_executable(test.exe test.cpp )
  
  set(LIBS boost_program_options mpfr boost_serialization) 

  target_link_libraries(blind.exe Base ${LIBS}   )
  target_link_libraries(test.exe Base ${LIBS}   )

endif()