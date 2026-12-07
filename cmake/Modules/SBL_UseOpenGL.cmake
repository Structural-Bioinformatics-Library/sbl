find_package(OpenGL)

if(OPENGL_FOUND)
  set(SBL_COMMON_LIBS ${SBL_COMMON_LIBS} ${OPENGL_gl_LIBRARY} ${OPENGL_glu_LIBRARY})
else()
  set(SBL_WITH_OpenGL OFF)
endif()
