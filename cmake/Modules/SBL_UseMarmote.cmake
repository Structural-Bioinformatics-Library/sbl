message(STATUS "Looking for Marmote library...")

find_package(Marmote)

if(Marmote_FOUND) 
  message(STATUS "Marmote library incl dir: ${Marmote_INCLUDE_DIR}")
  message(STATUS "Marmote library lib  dir: ${Marmote_LIBRARIES_DIR}")
  
  include_directories(${Marmote_INCLUDE_DIR})
  link_directories(${Marmote_LIBRARIES_DIR})
<<<<<<< HEAD

  # Libraries provided by Marmote
  set(SBL_COMMON_LIBS ${SBL_COMMON_LIBS}   MarmoteCore   psi  Xborne) #distribution

=======
  
  set(SBL_COMMON_LIBS ${SBL_COMMON_LIBS}   MarmoteCore   psi  Xborne) 
>>>>>>> origin/develop
  add_definitions("-DSBL_WITH_Marmote")
else()
  message(STATUS "Marmote library not found")
  set(SBL_WITH_Marmote OFF)
endif()
<<<<<<< HEAD
=======

# $ g++ -ansi -Wall -pedantic -g 
# -IMAR_DIR/include appli.cpp -o appli 
# -LMAR_DIR/lib 
# -lMarmoteCore -lXborne -lpsi -lboost_thread -lboost_filesystem -lboost_system
>>>>>>> origin/develop
