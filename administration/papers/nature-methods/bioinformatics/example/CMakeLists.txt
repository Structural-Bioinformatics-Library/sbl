cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS CGAL MPFR GMP Boost)
find_package(SBL)
include(${SBL_USE_FILE}) 
create_sbl_program(sbl-vorlume-example)
