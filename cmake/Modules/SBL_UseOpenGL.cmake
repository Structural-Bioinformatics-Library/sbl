find_package(OpenGL)

if(OPENGL_FOUND)
  set(SBL_COMMON_LIBS ${SBL_COMMON_LIBS} ${OPENGL_gl_LIBRARY} ${OPENGL_glu_LIBRARY})
else()
  message(STATUS "This program requires the OpenGL library, and will not be compiled.")
  set(SBL_WITH_OpenGL OFF)
endif()