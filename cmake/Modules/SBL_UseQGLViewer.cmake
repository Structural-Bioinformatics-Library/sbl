find_package(QGLViewer)

if(QGLVIEWER_FOUND)
  set(QGLVIEWER_LIB ${QGLVIEWER_LIBRARY_RELEASE})
  set(SBL_COMMON_LIBS ${SBL_COMMON_LIBS} ${QGLVIEWER_LIB})
else()
  message(STATUS "This program requires the QGLViewer library, and will not be compiled.")
  set(SBL_WITH_QGLViewer OFF)
endif()