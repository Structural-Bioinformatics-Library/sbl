message(STATUS "Looking for Boost library...")

if(BUILD_STATIC_SBL AND NOT (WIN32 OR WIN64))
  set(Boost_USE_STATIC_LIBS ON)
else()
  add_definitions(-DBOOST_ALL_DYN_LINK)
endif()

find_package(Boost COMPONENTS regex program_options filesystem serialization thread system date_time REQUIRED)

if(Boost_FOUND)
  
  message(STATUS "Boost library found: ${Boost_LIBRARY_DIRS}")
  include_directories(${Boost_INCLUDE_DIR})
  link_directories(${Boost_LIBRARY_DIRS})
  if(SBL_COMMON_LIBS)
    set(SBL_COMMON_LIBS "${SBL_COMMON_LIBS};${Boost_REGEX_LIBRARY};${Boost_PROGRAM_OPTIONS_LIBRARY};${Boost_FILESYSTEM_LIBRARY};${Boost_SERIALIZATION_LIBRARY};${Boost_THREAD_LIBRARY};${Boost_SYSTEM_LIBRARY};${Boost_DATE_TIME_LIBRARY}")
  else()
    set(SBL_COMMON_LIBS "${Boost_REGEX_LIBRARY};${Boost_PROGRAM_OPTIONS_LIBRARY};${Boost_FILESYSTEM_LIBRARY};${Boost_SERIALIZATION_LIBRARY};${Boost_THREAD_LIBRARY};${Boost_SYSTEM_LIBRARY};${Boost_DATE_TIME_LIBRARY}")
    #    set(SBL_COMMON_LIBS "${SBL_COMMON_LIBS};${Boost_REGEX_LIBRARY};${Boost_PROGRAM_OPTIONS_LIBRARY};${Boost_FILESYSTEM_LIBRARY};${Boost_SERIALIZATION_LIBRARY};${Boost_THREAD_LIBRARY};${Boost_SYSTEM_LIBRARY}")
    #  else()
    #    set(SBL_COMMON_LIBS "${Boost_REGEX_LIBRARY};${Boost_PROGRAM_OPTIONS_LIBRARY};${Boost_FILESYSTEM_LIBRARY};${Boost_SERIALIZATION_LIBRARY};${Boost_THREAD_LIBRARY};${Boost_SYSTEM_LIBRARY}")
  endif()

  #In 1.59, no more BOOST_PFTO
  if(${Boost_MAJOR_VERSION} EQUAL "1" AND ${Boost_MINOR_VERSION} GREATER "58")
    add_definitions(-DBOOST_PFTO=)
  endif()

else()
  message(STATUS "This program requires the Boost library, and will not be compiled.")
  set(SBL_WITH_Boost OFF)
endif()