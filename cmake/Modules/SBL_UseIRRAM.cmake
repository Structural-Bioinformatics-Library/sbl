message(STATUS "Looking for iRRAM library...")

# iRRAM: exact real arithmetic (http://irram.uni-trier.de), located with the environment variable IRRAM_DIR
find_path(IRRAM_INCLUDE_DIR iRRAM.h HINTS $ENV{IRRAM_DIR}/include)
find_library(IRRAM_LIBRARY iRRAM HINTS $ENV{IRRAM_DIR}/lib)

if(IRRAM_INCLUDE_DIR AND IRRAM_LIBRARY)
  set(IRRAM_FOUND ON)
  message(STATUS "iRRAM library found: ${IRRAM_LIBRARY}")
  include_directories(${IRRAM_INCLUDE_DIR})
  set(SBL_COMMON_LIBS ${SBL_COMMON_LIBS} ${IRRAM_LIBRARY})
else()
  set(IRRAM_FOUND OFF)
  set(SBL_WITH_IRRAM OFF)
endif()
