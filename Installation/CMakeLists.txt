cmake_minimum_required(VERSION 2.4.5)

set(CMAKE_ALLOW_LOOSE_LOOP_CONSTRUCTS true)

if ( COMMAND cmake_policy )
  cmake_policy( SET CMP0003 NEW )  
endif()

#take the current config file
set(CMAKE_PREFIX_PATH ${CMAKE_PREFIX_PATH} ${CMAKE_CURRENT_SOURCE_DIR})

#install the headers
install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/include DESTINATION ${CMAKE_INSTALL_PREFIX})

#install the cmake modules
file(GLOB CONFIG_FILES RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}/cmake/modules" "${CMAKE_CURRENT_SOURCE_DIR}/cmake/modules/*")
foreach(config_file ${CONFIG_FILES})
  install(FILES ${CMAKE_CURRENT_SOURCE_DIR}/cmake/modules/${config_file} DESTINATION ${CMAKE_INSTALL_PREFIX}/lib/ABSSS)
endforeach()

if ( WITH_EXAMPLES ) 

# list examples in ABS-core
file(GLOB EXAMPLES_DIR RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}/examples" "${CMAKE_CURRENT_SOURCE_DIR}/examples/*")

#include CMakeLists.txt
foreach(dir ${EXAMPLES_DIR})
    if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/examples/${dir}/CMakeLists.txt) 
      add_subdirectory(${CMAKE_CURRENT_SOURCE_DIR}/examples/${dir})
    endif()
endforeach()

endif()

if ( WITH_TESTS ) 

# list tests in ABS-core
file(GLOB TESTS_DIR RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}/tests" "${CMAKE_CURRENT_SOURCE_DIR}/tests/*")

#include CMakeLists.txt
foreach(dir ${TESTS_DIR})
    if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/tests/${dir}/CMakeLists.txt) 
      add_subdirectory(${CMAKE_CURRENT_SOURCE_DIR}/tests/${dir}) 
    endif()
endforeach()

include (CTest)

endif()


# list applications in ABS-applications
file(GLOB APPLICATIONS_DIR RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}/applications" "${CMAKE_CURRENT_SOURCE_DIR}/applications/*")

#install application scripts from python
foreach(dir ${APPLICATIONS_DIR})
    if(EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/applications/${dir}/python) 
      install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/applications/${dir}/python DESTINATION ${CMAKE_INSTALL_PREFIX}/bin)
    endif()
endforeach()

if ( WITH_APPLICATIONS OR WITH_STATIC_APPLICATIONS )

#include CMakeLists.txt
foreach(dir ${APPLICATIONS_DIR})
    if(EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/applications/${dir}/src/CMakeLists.txt) 
      add_subdirectory(${CMAKE_CURRENT_SOURCE_DIR}/applications/${dir}/src)
    endif()
endforeach()

# list applications in ABS-applications
file(GLOB APPLICATIONS_DIR RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}/applications" "${CMAKE_CURRENT_SOURCE_DIR}/applications/*")

endif()
