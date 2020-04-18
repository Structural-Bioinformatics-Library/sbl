cmake_minimum_required (VERSION 2.6)
project (HMC)
set(CMAKE_CXX_STANDARD 17)

FIND_PACKAGE( Boost COMPONENTS program_options REQUIRED )

if(DEFINED ENV{IRRAM_DIR})
  MESSAGE(STATUS "iRRAM found")
  if( EXISTS ${IRRAM_DIR}/lib )
    # and  (EXISTS ${IRRAM_DIR}/include))
   #set(IRRAM_INSTALL_PATH "/user/achevall/home/projects/proj-soft/IRRAM/iRRAM-master/installed")
   include_directories($ENV{IRRAM_DIR}/include)
    MESSAGE(STATUS "include for irram is $ENV{IRRAM_DIR}/include")
   include_directories(${Boost_INCLUDE_DIR} )

   link_directories($ENV{IRRAM_DIR}/lib)
   add_executable(HMC_Point_Generator HMC_Point_Generator.cpp)
   
#   target_link_libraries(HMC_Point_Generator iRRAM mpfr gmp)
#   TARGET_LINK_LIBRARIES(HMC_Point_Generator LINK_PUBLIC ${Boost_LIBRARIES} )
target_link_libraries(HMC_Point_Generator iRRAM mpfr gmp  ${Boost_LIBRARIES} )
 else()
   MESSAGE(STATUS "iRRAM installed but /lib and/or /include not found")
 endif()

else()
  MESSAGE(STATUS "iRRAM not found: install and define IRRAM_DIR")
endif()

