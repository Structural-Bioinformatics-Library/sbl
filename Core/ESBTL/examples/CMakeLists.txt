cmake_minimum_required(VERSION 3.16)
project(ESBTL_benchmark)

if(POLICY CMP0167)
  cmake_policy(SET CMP0167 NEW)
endif()

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Find SBL root (3 levels up from examples/)
get_filename_component(SBL_DIR "${CMAKE_CURRENT_SOURCE_DIR}/../../.." ABSOLUTE)
message(STATUS "SBL_DIR: ${SBL_DIR}")

# Add SBL include paths
include_directories(
    ${SBL_DIR}/Core/ESBTL/include
    ${SBL_DIR}/Core/Molecular_system/include
    ${SBL_DIR}/Core/Module_base/include
)

# Find required packages
find_package(CGAL REQUIRED)
find_package(Boost REQUIRED COMPONENTS program_options filesystem)

# cifpp requires FastFloat - find it first
find_package(FastFloat QUIET)
if(NOT FastFloat_FOUND)
    # Try to find it in common locations
    find_path(FASTFLOAT_INCLUDE_DIR fast_float/fast_float.h
        HINTS 
            $ENV{CONDA_PREFIX}/include
            ${CMAKE_PREFIX_PATH}/include
            /usr/local/include
            /usr/include
    )
    if(FASTFLOAT_INCLUDE_DIR)
        message(STATUS "Found FastFloat headers: ${FASTFLOAT_INCLUDE_DIR}")
        # Create imported target if not exists
        if(NOT TARGET FastFloat::fast_float)
            add_library(FastFloat::fast_float INTERFACE IMPORTED)
            set_target_properties(FastFloat::fast_float PROPERTIES
                INTERFACE_INCLUDE_DIRECTORIES "${FASTFLOAT_INCLUDE_DIR}")
        endif()
    endif()
endif()

find_package(cifpp REQUIRED)

# Add include directories from packages
include_directories(${CGAL_INCLUDE_DIRS})
include_directories(${Boost_INCLUDE_DIRS})

# Build benchmark
add_executable(benchmark_loaders benchmark_loaders.cpp)

target_link_libraries(benchmark_loaders
    CGAL::CGAL
    Boost::program_options
    Boost::filesystem
    cifpp::cifpp
)

message(STATUS "Build with: mkdir build && cd build && cmake .. && make")

