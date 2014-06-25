function(create_single_source_sbl_program arg)
    add_executable(${arg}.exe ${arg}.cpp) 
    target_link_libraries(${arg}.exe ${SBL_COMMON_LIBS}) 
endfunction()

function(create_single_source_sbl_application arg)
    create_single_source_sbl_program(${arg})
    install(TARGETS ${arg}.exe DESTINATION "${CMAKE_INSTALL_PREFIX}/bin") 
endfunction()