message(STATUS "Looking for Boost library...")

find_package(Boost)

if(Boost_FOUND)

  if(BUILD_STATIC_SBL)
    set(Boost_USE_STATIC_LIBS ON)
  endif()
  
  message(STATUS "Boost library found: $ENV{Boost_DIR}")
  include_directories($ENV{Boost_DIR}/include)
  link_directories($ENV{Boost_DIR}/lib)
  set(SBL_COMMON_LIBS ${SBL_COMMON_LIBS} boost_regex boost_program_options boost_filesystem boost_serialization boost_thread boost_system)

else()
  message(STATUS "This program requires the Boost library, and will not be compiled.")
  set(SBL_WITH_Boost OFF)
endif()