project(KPAX)

CMAKE_MINIMUM_REQUIRED(VERSION 3.12)

# unary_function is required by boost and seqan, but xcode does not provide it by defaults in newer versions to enable it, set this flag : _LIBCPP_ENABLE_CXX17_REMOVED_UNARY_BINARY_FUNCTION
set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -D_LIBCPP_ENABLE_CXX17_REMOVED_UNARY_BINARY_FUNCTION -DBOOST_TIMER_ENABLE_DEPRECATED")

set(SBL_USE_LIBS CGAL Boost MPFR GMP cifpp SeqAn)
set(CMAKE_C_FLAGS_DEBUG "-DMY_DEBUG")

if(CMAKE_CXX_COMPILER_ID MATCHES "Clang")
   add_compile_options(-Wno-register)
   add_compile_options(-Wno-missing-template-arg-list-after-template-kw)
endif()

find_package(SBL)
if ( SBL_FOUND )
  include(${SBL_USE_FILE})

  create_sbl_application(sbl-kpax-iterative-alignment)

endif()
