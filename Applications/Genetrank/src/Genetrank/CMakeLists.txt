cmake_minimum_required(VERSION 3.16)
project(Genetrank)

set(SBL_USE_LIBS Boost Marmote)
find_package(SBL)

if(SBL_FOUND)
  include(${SBL_USE_FILE})

  if(NOT SBL_MISSING_DEPENDENCIES)
    create_sbl_application(sbl-genetrank-Markov-models Application_manager_Markov_models_blind)
    create_sbl_application(sbl-genetrank-hit-probabilities Application_manager_hit_probabilities_blind)
  endif()
endif()
