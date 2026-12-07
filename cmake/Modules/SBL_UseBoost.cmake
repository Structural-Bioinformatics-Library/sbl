message(STATUS "Looking for Boost library...")

if(BUILD_STATIC_SBL)
  set(Boost_USE_STATIC_LIBS ON)
  set(Boost_USE_MULTITHREADED ON) 
  #set(Boost_USE_STATIC_RUNTIME ON) 
  #add_definitions(-DBOOST_THREAD_USE_LIB)
else()
  add_definitions(-DBOOST_ALL_DYN_LINK)
endif()

find_package(Boost COMPONENTS regex program_options filesystem serialization system date_time iostreams random thread REQUIRED)
find_package(Threads) 

if(Boost_FOUND AND Threads_FOUND)
  
  message(STATUS "Boost library found: ${Boost_LIBRARY_DIRS}")
  include_directories(${Boost_INCLUDE_DIRS}) # set by both FindBoost and BoostConfig.cmake
  link_directories(${Boost_LIBRARY_DIRS})

  if(SBL_COMMON_LIBS)
    #set(SBL_COMMON_LIBS "${SBL_COMMON_LIBS} ${Boost_REGEX_LIBRARY} ${Boost_PROGRAM_OPTIONS_LIBRARY} ${Boost_FILESYSTEM_LIBRARY} ${Boost_SERIALIZATION_LIBRARY} ${Boost_SYSTEM_LIBRARY} ${Boost_DATE_TIME_LIBRARY} ${Boost_IOSTREAMS_LIBRARY} ${Boost_RANDOM_LIBRARY} ${Boost_THREAD_LIBRARY}")
    set(SBL_COMMON_LIBS "${SBL_COMMON_LIBS};${Boost_LIBRARIES}")
    #set(SBL_COMMON_LIBS "${SBL_COMMON_LIBS};${CMAKE_THREAD_LIBS_INIT};${Boost_LIBRARIES}")
  else()
    set(SBL_COMMON_LIBS "${Boost_LIBRARIES}")
    #set(SBL_COMMON_LIBS "${CMAKE_THREAD_LIBS_INIT};${Boost_LIBRARIES}")
  endif()



  #In 1.59, no more BOOST_PFTO
  if(${Boost_MAJOR_VERSION} GREATER "0" AND ${Boost_MINOR_VERSION} GREATER "58")
    add_definitions(-DBOOST_PFTO=)    
  endif()
  
#In 1.61, the windup method of the serilization library returns a
  #bool instead of void.
  if(${Boost_MAJOR_VERSION} GREATER "0" AND ${Boost_MINOR_VERSION} GREATER "60")
    add_definitions(-DBOOST_SERIALIZATION_WINDUP_BOOL=1)
  else()
    add_definitions(-DBOOST_SERIALIZATION_WINDUP_BOOL=0)    
  endif()

else()
  set(SBL_WITH_Boost OFF)
endif()
