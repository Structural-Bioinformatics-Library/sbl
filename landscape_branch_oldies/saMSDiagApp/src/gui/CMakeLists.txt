# Created by the script cgal_create_cmake_script
# This is the CMake script for compiling a CGAL application.

project(Test)

cmake_minimum_required(VERSION 2.4.5)

set(CMAKE_ALLOW_LOOSE_LOOP_CONSTRUCTS true)
set (CMAKE_BUILD_TYPE Debug) 
 
if ( COMMAND cmake_policy )
  cmake_policy( SET CMP0003 NEW )  
endif()
 
find_package(CGAL)
if ( CGAL_FOUND )
message(STATUS "CGAL_FOUND")
include(${CGAL_USE_FILE})
endif()

set( QT_USE_QTXML    TRUE )
set( QT_USE_QTMAIN   TRUE )
set( QT_USE_QTSCRIPT  TRUE )
set( QT_USE_QTOPENGL  TRUE )

find_package(CGAL  COMPONENTS Qt4 Core)
if ( CGAL_Qt4_FOUND )
message(STATUS "CGAL_Qt4_FOUND")
endif()


find_package(Qt4)
if ( QT4_FOUND )
message(STATUS "QT4_FOUND")
include(${QT_USE_FILE})
endif()

find_package(OpenGL)
if ( OPENGL_FOUND )
message(STATUS "OPENGL_FOUND")
endif()



find_package(QGLViewer)
if ( QGLVIEWER_FOUND )
message(STATUS "QGLVIEWER_FOUND")
set(QGLVIEWER_LIB ${QGLVIEWER_LIBRARY_RELEASE})
else()
include_directories($ENV{QGLVIEWERROOT}/../include)
set(QGLVIEWER_LIB $ENV{QGLVIEWERROOT}/libQGLViewer.so)
endif()

find_package(ABSSS)
find_package(ABSSSA)
if ( ABSSS_FOUND AND ABSSSA_FOUND)

  include( ${CGAL_USE_FILE} )
  include( ${ABSSS_USE_FILE} )
  include( ${ABSSSA_USE_FILE} )
endif()

##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
## Visu
##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if ( CGAL_FOUND AND OPENGL_FOUND AND QT4_FOUND)  

#ADD main directory	
	
  include_directories(.)
  include_directories(..)
  include_directories($ENV{XDRFILE_INCLUDE_PATH})
  include_directories($ENV{ESBTL_INCLUDE})
  include_directories($ENV{RNA_INCLUDE})
  include_directories($ENV{ABS_SOFT_COMMON_INCLUDE_COPY}/../packages_dev/Misc_algos/include)
  include_directories($ENV{ABS_SOFT_COMMON_INCLUDE_COPY})
  include_directories($ENV{ABS_SOFT_COMMON_INCLUDE_COPY}/CGVOL)
  include_directories($ENV{ABS_SOFT_COMMON_INCLUDE_DEV})
  include_directories($ENV{ABS_SOFT_SUITE}/include)
  include_directories($ENV{BARRIERS_INCLUDE})
  include_directories($ENV{ANN_DIR}/include)
  link_directories($ENV{ANN_DIR}/lib)
  include_directories($ENV{EIGEN})
  set(LIBS boost_program_options boost_regex boost_serialization boost_filesystem boost_system   ANN)

  # ui file, created wih Qt Designer
  #qt4_wrap_ui(uis MorseSmale.ui)
  qt4_wrap_ui(uis MorseSmaleWithoutHasse.ui)

  #moc files for signal / slot systems
  qt4_automoc(visu.cpp)

  add_executable(visu.exe ${uis} visu.cpp)

   
  target_link_libraries(visu.exe ${LIBS})
  target_link_libraries(visu.exe ${CGAL_LIBRARIES} ${CGAL_3RD_PARTY_LIBRARIES})
  target_link_libraries(visu.exe ${QT_LIBRARIES} ${QGLVIEWER_LIB})
  target_link_libraries(visu.exe ${OPENGL_gl_LIBRARY} ${OPENGL_glu_LIBRARY} )  

else()
  
      message(STATUS "NOTICE: CGAL, QT4 and OPENGL are required and this program will not be compiled.")  

endif()
