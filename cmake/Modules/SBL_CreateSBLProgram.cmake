#Creates a target <arg_1>.exe from the main source file <arg_1>.cpp,
#and possibly linking to all other optional sources <arg_n>.cpp
function(create_sbl_program arg)
    if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/${arg}.cpp")
      set(SBL_LOCAL_CPPS ${arg}.cpp)
    elseif(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/${arg}.c")
      set(SBL_LOCAL_CPPS ${arg}.c)
    elseif(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/${arg}.C")
      set(SBL_LOCAL_CPPS ${arg}.C)
    endif()
      foreach(f ${ARGN})
        if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/${f}.cpp")
          set(SBL_LOCAL_CPPS ${SBL_LOCAL_CPPS} ${f}.cpp)
        elseif(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/${f}.c")
          set(SBL_LOCAL_CPPS ${SBL_LOCAL_CPPS} ${f}.c)
        elseif(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/${f}.C")
          set(SBL_LOCAL_CPPS ${SBL_LOCAL_CPPS} ${f}.C)
        endif()
      endforeach()
    if(WIN32 OR WIN64)
      set(program_name ${arg})
    else()
      set(program_name ${arg}.exe)
    endif()

    add_executable(${program_name} ${SBL_LOCAL_CPPS})

    if(BUILD_STATIC_SBL)
      set_target_properties(${program_name} PROPERTIES LINK_SEARCH_END_STATIC 1)
    endif()
    target_link_libraries(${program_name} ${SBL_COMMON_LIBS}) 
endfunction()

#Does the same as previously but allows in addition to install the
#resulting program in a bin directory at installation time.
function(create_sbl_application arg)
  create_sbl_program(${arg} ${ARGN})
  install(TARGETS ${program_name} DESTINATION "${CMAKE_INSTALL_PREFIX}/bin") 
endfunction()

#Creates a target <arg_1>.exe using visual components such as Qt,
#OpenGL and QGLViewer. It works exactly as create_sbl_program, but
#uses the qt4 precompilation wrappers on all local .ui files and the
#main .cpp file.
function(create_sbl_visual_program arg)
    set(SBL_LOCAL_CPPS ${arg}.cpp)
    foreach(f ${ARGN})
       set(SBL_LOCAL_CPPS ${SBL_LOCAL_CPPS} ${f}.cpp)
    endforeach()
    file(GLOB UI_FILES "${CMAKE_SOURCE_DIR}/*ui")
    qt4_wrap_ui(uis ${UI_FILES})
    qt4_automoc(${arg}.cpp)
    add_executable(${program_name} ${uis} ${SBL_LOCAL_CPPS}) 
    target_link_libraries(${program_name} ${SBL_COMMON_LIBS}) 
endfunction()
