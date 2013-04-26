cmake_minimum_required(VERSION 2.4.5)

set(CMAKE_ALLOW_LOOSE_LOOP_CONSTRUCTS true)

if ( COMMAND cmake_policy )
  cmake_policy( SET CMP0003 NEW )  
endif()

if ( WITH_EXAMPLES ) 

# list examples in ABS-core
file(GLOB EXAMPLES_DIR RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}/examples" "${CMAKE_CURRENT_SOURCE_DIR}/examples/*")

#include CMakeLists.txt
foreach(dir ${EXAMPLES_DIR})
    include(${CMAKE_CURRENT_SOURCE_DIR}/examples/${dir}/CMakeLists.txt)
endforeach()

endif()

if ( WITH_TESTS ) 

# list tests in ABS-core
file(GLOB TESTS_DIR RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}/tests" "${CMAKE_CURRENT_SOURCE_DIR}/tests/*")

#include CMakeLists.txt
foreach(dir ${TESTS_DIR})
    include(${CMAKE_CURRENT_SOURCE_DIR}/tests/${dir}/CMakeLists.txt) 
endforeach()

endif()

if ( WITH_APPLICATIONS )

# list applications in ABS-applications
file(GLOB APPLICATIONS_DIR RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}/applications" "${CMAKE_CURRENT_SOURCE_DIR}/applications/*")

#include CMakeLists.txt
foreach(dir ${APPLICATIONS_DIR})
    include(${CMAKE_CURRENT_SOURCE_DIR}/applications/${dir}/src/CMakeLists.txt)
endforeach()

endif()
