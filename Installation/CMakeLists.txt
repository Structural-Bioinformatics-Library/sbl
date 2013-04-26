cmake_minimum_required(VERSION 2.4.5)

set(CMAKE_ALLOW_LOOSE_LOOP_CONSTRUCTS true)

if ( COMMAND cmake_policy )
  cmake_policy( SET CMP0003 NEW )  
endif()

install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/include DESTINATION ${CMAKE_INSTALL_PREFIX})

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

if ( WITH_APPLICATIONS )

# list applications in ABS-applications
file(GLOB APPLICATIONS_DIR RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}/applications" "${CMAKE_CURRENT_SOURCE_DIR}/applications/*")

#set the bin dir
set(CMAKE_ABS_APPLICATIONS_BIN_DIR "${CMAKE_INSTALL_PREFIX}/bin")
message("${CMAKE_ABS_APPLICATIONS_BIN_DIR}")

#include CMakeLists.txt
foreach(dir ${APPLICATIONS_DIR})
    if(EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/applications/${dir}/src/CMakeLists.txt) 
      add_subdirectory(${CMAKE_CURRENT_SOURCE_DIR}/applications/${dir}/src)
    endif()
endforeach()

endif()
