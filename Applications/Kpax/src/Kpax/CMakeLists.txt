project(KPAX)

CMAKE_MINIMUM_REQUIRED(VERSION 3.12)

set(SBL_USE_LIBS CGAL Boost MPFR GMP cifpp Seqan)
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
