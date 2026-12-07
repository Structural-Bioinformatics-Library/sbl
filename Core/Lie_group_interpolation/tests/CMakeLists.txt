set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

set(SBL_USE_LIBS CGAL Eigen Boost MPFR GMP)
find_package(SBL)

find_package(Catch2 3 CONFIG REQUIRED)

# Test discovery support
enable_testing()
include(CTest)
include(Catch)

if (SBL_FOUND)

  include(${SBL_USE_FILE})

  if(SBL_UNIT_TESTS)
    #create_sbl_program(test_SE3)
    #add_test(NAME test_SE3 COMMAND test_SE3.exe)

    #create_sbl_program(test_exp_log)
    #add_test(NAME test_exp_log COMMAND test_exp_log.exe)

    #create_sbl_program(test_motions)
    #add_test(NAME test_motions COMMAND test_motions.exe)

    #create_sbl_program(test_exp_log)
    add_executable(test_exp_log test_exp_log.cpp)
    target_link_libraries(test_exp_log PRIVATE
        Catch2::Catch2WithMain
    )
    add_test(NAME test_exp_log COMMAND test_exp_log)

    #create_sbl_program(test_motions)
    add_executable(test_motions test_motions.cpp)
    target_link_libraries(test_motions PRIVATE
        Catch2::Catch2WithMain
    )
    add_test(NAME test_motions COMMAND test_motions)

    add_executable(test_integration test_integration.cpp)
    target_link_libraries(test_integration PRIVATE
        Catch2::Catch2WithMain
    )
    add_test(NAME test_integration COMMAND test_integration)

    add_executable(test_mpfr_kernel test_mpfr_kernel.cpp)
    target_link_libraries(test_mpfr_kernel PRIVATE
        Catch2::Catch2WithMain ${MPFR_LIBRARIES} ${GMP_LIBRARIES}
    )
    add_test(NAME test_mpfr_kernel COMMAND test_mpfr_kernel)
  endif()

endif()
