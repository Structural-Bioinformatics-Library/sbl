set( QT_USE_QTMAIN   ON )
set( QT_USE_QTSCRIPT ON )
set( QT_USE_QTXML    ON )

find_package(Qt4)

if(QT4_FOUND)
  include(${QT_USE_FILE})
  set(SBL_COMMON_LIBS ${SBL_COMMON_LIBS} ${QT_LIBRARIES})
else()
  message(STATUS "This program requires the Qt4 library, and will not be compiled.")
  set(SBL_WITH_Qt4 OFF)
endif()