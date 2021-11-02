cmake_minimum_required(VERSION 3.12)




set(SBL_USE_LIBS ESBTL CGAL Eigen Boost MPFR GMP)
set(SBL_USE_OPT_LIBS MPFI)
find_package(SBL)

if(SBL_FOUND)

  include(${SBL_USE_FILE})
  create_sbl_program(example_rotation_3)
endif()


#set(SOURCES ${RS_INC_DIR}/mpfi.h ${RS_INC_DIR}/mpfi_io.h ${RS_INC_DIR}/rs3_basic.h ${RS_INC_DIR}/rs3_config.h ${RS_INC_DIR}/rs3_fncts.h ${RS_INC_DIR}/rs3_gc.h ${RS_INC_DIR}/rs_exports.h ${RS_INC_DIR}/rsversion.h)
#add_executable(${SOURCES})
#include_directories(/user/todonnel/home/todonnel/librs_3.1.0/include)
