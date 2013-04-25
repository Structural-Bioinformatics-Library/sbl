project(ABSCoreInclude)

cmake_minimum_required(VERSION 2.4.5)

set(CMAKE_ALLOW_LOOSE_LOOP_CONSTRUCTS true)

set(CMAKE_INSTALL_PREFIX ".")

if ( COMMAND cmake_policy )
  cmake_policy( SET CMP0003 NEW )  
endif()

#--------------------------------------------------------------------#
#                            Installing ABS-core                     #
#--------------------------------------------------------------------#

# list packages in ABS-core
file(GLOB ABS_CORE_CONFIGURED_PACKAGES RELATIVE "/user/tdreyfus/home/projects/abs-soft-suite/ABS-core" "/user/tdreyfus/home/projects/abs-soft-suite/ABS-core/*")

# install include of ABS-core
foreach(dir ${ABS_CORE_CONFIGURED_PACKAGES})
  if (EXISTS /user/tdreyfus/home/projects/abs-soft-suite/ABS-core/${dir}/include) 
    install(DIRECTORY /user/tdreyfus/home/projects/abs-soft-suite/ABS-core/${dir}/include DESTINATION ABS-core)
  endif()
  if (EXISTS /user/tdreyfus/home/projects/abs-soft-suite/ABS-core/${dir}/doc) 
    install(DIRECTORY /user/tdreyfus/home/projects/abs-soft-suite/ABS-core/${dir}/doc DESTINATION .)
  endif()
  if (EXISTS /user/tdreyfus/home/projects/abs-soft-suite/ABS-core/${dir}/examples) 
    install(DIRECTORY /user/tdreyfus/home/projects/abs-soft-suite/ABS-core/${dir}/examples DESTINATION .)
  endif()
endforeach()

#--------------------------------------------------------------------#
#                            Installing ABS-models                   #
#--------------------------------------------------------------------#

# list packages in ABS-models
file(GLOB ABS_MODELS_CONFIGURED_PACKAGES RELATIVE "/user/tdreyfus/home/projects/abs-soft-suite/ABS-models" "/user/tdreyfus/home/projects/abs-soft-suite/ABS-models/*")

# install include of ABS-models
foreach(dir ${ABS_MODELS_CONFIGURED_PACKAGES})
  if (EXISTS /user/tdreyfus/home/projects/abs-soft-suite/ABS-models/${dir}/include) 
    install(DIRECTORY /user/tdreyfus/home/projects/abs-soft-suite/ABS-models/${dir}/include DESTINATION ABS-models/${dir})
  endif()
  if (EXISTS /user/tdreyfus/home/projects/abs-soft-suite/ABS-models/${dir}/doc) 
    install(DIRECTORY /user/tdreyfus/home/projects/abs-soft-suite/ABS-models/${dir}/doc DESTINATION .)
  endif()
endforeach()

#--------------------------------------------------------------------#
#                            Installing ABS-applications             #
#--------------------------------------------------------------------#

# list packages in ABS-applications
file(GLOB ABS_APPLICATIONS_CONFIGURED_PACKAGES RELATIVE "/user/tdreyfus/home/projects/abs-soft-suite/ABS-applications" "/user/tdreyfus/home/projects/abs-soft-suite/ABS-applications/*")

# install include and sources of ABS-applications
foreach(dir ${ABS_APPLICATIONS_CONFIGURED_PACKAGES})
  if (EXISTS /user/tdreyfus/home/projects/abs-soft-suite/ABS-applications/${dir}/include) 
    install(DIRECTORY /user/tdreyfus/home/projects/abs-soft-suite/ABS-applications/${dir}/include DESTINATION ABS-applications/${dir})
  endif()
  if (EXISTS /user/tdreyfus/home/projects/abs-soft-suite/ABS-applications/${dir}/sources) 
    install(DIRECTORY /user/tdreyfus/home/projects/abs-soft-suite/ABS-applications/${dir}/sources DESTINATION ABS-applications/${dir})
  endif()
  if (EXISTS /user/tdreyfus/home/projects/abs-soft-suite/ABS-applications/${dir}/doc) 
    install(DIRECTORY /user/tdreyfus/home/projects/abs-soft-suite/ABS-applications/${dir}/doc DESTINATION .)
  endif()
  if (EXISTS /user/tdreyfus/home/projects/abs-soft-suite/ABS-applications/${dir}/plugins) 
    install(DIRECTORY /user/tdreyfus/home/projects/abs-soft-suite/ABS-applications/${dir}/plugins DESTINATION .)
  endif()
endforeach()



include(CPack) 
