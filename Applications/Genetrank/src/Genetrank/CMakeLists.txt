project( application_skeleton )

CMAKE_MINIMUM_REQUIRED(VERSION 3.12)
#SET(CMAKE_CXX_COMPILER /usr/bin/clang)
#SET(CMAKE_CXX_COMPILER /usr/bin/gcc)
#SET ( CMAKE_CXX_STANDARD 17 )
#SET ( CMAKE_CXX_STANDARD_REQUIRED ON )
#SET ( CMAKE_CXX_FLAGS "-ltbb" )


set(SBL_USE_LIBS Boost Marmote)

# The find_package commands update variables, in particular ${SBL_COMMON_LIBS}
# See e.g. 
find_package(SBL)
find_package(Marmote)

if (SBL_FOUND)

  include(${SBL_USE_FILE})
  if(NOT SBL_MISSING_DEPENDENCIES)
    create_sbl_application(sbl-genetrank-Markov-models Application_manager_Markov_models_blind)
    create_sbl_application(sbl-genetrank-hit-probabilities Application_manager_hit_probabilities_blind)
 
    # # The local cpp files, put into a library
    # set(CFILES Application_manager_Markov_models_blind.cpp   Application_manager_hit_probabilities_blind.cpp)
    # add_library (Base STATIC ${CFILES})
    # # The 2 executables
    # add_executable(sbl-genetrank-Markov-models.exe  sbl-genetrank-Markov-models.cpp)
    # add_executable(sbl-genetrank-hit-probabilities.exe   sbl-genetrank-hit-probabilities.cpp)
    # # Note that local files must be included before, for ld to resolv the link
    # set(LIBS Base ${SBL_COMMON_LIBS})
    # # The link
    # target_link_libraries(sbl-genetrank-Markov-models.exe ${LIBS})
    # target_link_libraries(sbl-genetrank-hit-probabilities.exe ${LIBS})

  endif()

endif()
