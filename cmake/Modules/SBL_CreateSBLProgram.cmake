# call as function(copy_sbl_python_modules_package_root source_dir)
function(sbl_copy_python_modules source_dir dest_dir)

    file(GLOB PY_FILES "${source_dir}/*.py")
    
    if(PY_FILES)
        install(
            FILES ${PY_FILES}
            DESTINATION "${dest_dir}"
        )
        message(STATUS "Installing Python files: ${PY_FILES}")
    else()
        message(WARNING "No Python files found in ${source_dir}")
    endif()
endfunction()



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
    # Was hard-coded to 17 here, which silently overrode any CMAKE_CXX_STANDARD the package had
    # set. Resolved at call time so packages needing a newer standard (Motion_planning and
    # Lie_group_interpolation use C++20 concepts) can set it; everything else still gets 17.
    if(DEFINED CMAKE_CXX_STANDARD)
      set(_sbl_cxx_standard ${CMAKE_CXX_STANDARD})
    else()
      set(_sbl_cxx_standard 17)
    endif()
    set_target_properties(${program_name} PROPERTIES CXX_STANDARD ${_sbl_cxx_standard})
    set_target_properties(${program_name} PROPERTIES CXX_STANDARD_REQUIRED ON)
    if(BUILD_STATIC_SBL)
      set_target_properties(${program_name} PROPERTIES LINK_SEARCH_START_STATIC 1)
      set_target_properties(${program_name} PROPERTIES LINK_SEARCH_END_STATIC 1)
    endif()
    target_link_libraries(${program_name} ${SBL_COMMON_LIBS}) 
    install(TARGETS ${program_name} DESTINATION bin COMPONENT apps)
    #install(TARGETS ${program_name} DESTINATION "${CMAKE_INSTALL_PREFIX}/bin" COMPONENT apps)
endfunction()

#Identical to the previous function
#Nb: initially, containing the install() command, while create_sbl_program did not
function(create_sbl_application arg)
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

    # Was hard-coded to 17 here, which silently overrode any CMAKE_CXX_STANDARD the package had
    # set. Resolved at call time so packages needing a newer standard (Motion_planning and
    # Lie_group_interpolation use C++20 concepts) can set it; everything else still gets 17.
    if(DEFINED CMAKE_CXX_STANDARD)
      set(_sbl_cxx_standard ${CMAKE_CXX_STANDARD})
    else()
      set(_sbl_cxx_standard 17)
    endif()
    set_target_properties(${program_name} PROPERTIES CXX_STANDARD ${_sbl_cxx_standard})
    set_target_properties(${program_name} PROPERTIES CXX_STANDARD_REQUIRED ON)

    if(BUILD_STATIC_SBL)
      set_target_properties(${program_name} PROPERTIES LINK_SEARCH_START_STATIC 1)
      set_target_properties(${program_name} PROPERTIES LINK_SEARCH_END_STATIC 1)
    endif()
    target_link_libraries(${program_name} ${SBL_COMMON_LIBS})
    install(TARGETS ${program_name} DESTINATION bin COMPONENT apps)
    # install(TARGETS ${program_name} DESTINATION "${CMAKE_INSTALL_PREFIX}/bin" COMPONENT apps)
endfunction()

function(create_sbl_project_application arg1 arg2)
  if(NOT TARGET ${arg1})
    add_custom_target(${arg1})
  endif()
  create_sbl_application(${arg2})
  add_dependencies(${arg1} ${arg2}.exe)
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
    # Was hard-coded to 17 here, which silently overrode any CMAKE_CXX_STANDARD the package had
    # set. Resolved at call time so packages needing a newer standard (Motion_planning and
    # Lie_group_interpolation use C++20 concepts) can set it; everything else still gets 17.
    if(DEFINED CMAKE_CXX_STANDARD)
      set(_sbl_cxx_standard ${CMAKE_CXX_STANDARD})
    else()
      set(_sbl_cxx_standard 17)
    endif()
    set_target_properties(${program_name} PROPERTIES CXX_STANDARD ${_sbl_cxx_standard})
    set_target_properties(${program_name} PROPERTIES CXX_STANDARD_REQUIRED ON)
    target_link_libraries(${program_name} ${SBL_COMMON_LIBS}) 
endfunction()
