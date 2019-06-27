project( application_skeleton )

CMAKE_MINIMUM_REQUIRED(VERSION 2.6)
#SET(CMAKE_CXX_COMPILER /usr/bin/clang)
#SET(CMAKE_CXX_COMPILER /usr/bin/gcc)
#SET ( CMAKE_CXX_FLAGS "-H" )


set(SBL_USE_LIBS Boost Marmote)
find_package(SBL)
find_package(Marmote)# updates ${SBL_COMMON_LIBS}

if (SBL_FOUND)

  include(${SBL_USE_FILE})
  if(NOT SBL_MISSING_DEPENDENCIES)

    set(CFILES Application_manager_Markov_transition_matrix_blind.cpp   Application_manager_hit_vectors_blind.cpp)
    add_library (Base STATIC ${CFILES})

    add_executable(sbl-ppin-gen-Markov-transition-matrix.exe  sbl-ppin-gen-Markov-transition-matrix.cpp)
    add_executable(sbl-ppin-gen-hit-vectors.exe   sbl-ppin-gen-hit-vectors.cpp)
    
#    set(LIBS boost_program_options Base boost_regex     distribution    MarmoteCore  psi          Xborne)
    set(LIBS Base ${SBL_COMMON_LIBS})

    target_link_libraries(sbl-ppin-gen-Markov-transition-matrix.exe ${LIBS})
    target_link_libraries(sbl-ppin-gen-hit-vectors.exe ${LIBS})

    #create_sbl_application(sbl-ppin-gen-Markov-transition-matrix)
    #create_sbl_application(sbl-ppin-gen-hit-vectors)
  endif()

endif()

# find_package(SBL)
# set(SBL_USE_LIBS MARMOTE)

# find_package(MARMOTE)
# IF (${MARMOTE_FOUND})
#    MESSAGE(STATUS "Found mMARMOTE.")

#    include_directories(${MARMOTE_INCLUDE_DIR})
#    link_directories(${MARMOTE_LIBRARIES_DIR})
   
# ELSE (${MARMOTE_FOUND})
#    MESSAGE(STATUS "Could not locate MARMOTE.")
# ENDIF (${MARMOTE_FOUND})
# set(CFILES Application_manager_Markov_transition_matrix_blind.cpp Application_manager_hit_vectors_blind.cpp)
# add_library (Base STATIC ${CFILES})
  
# add_executable(sbl-ppin-gen-Markov-transition-matrix.exe  sbl-ppin-gen-Markov-transition-matrix.cpp)
# add_executable(sbl-ppin-gen-hit-vectors.exe   sbl-ppin-gen-hit-vectors.cpp)
  
# set(LIBS boost_program_options boost_regex)
# target_link_libraries(sbl-ppin-gen-Markov-transition-matrix.exe Base ${LIBS})



