project(Structural_motifs)

cmake_minimum_required(VERSION 3.12)

set(SBL_USE_LIBS ESBTL CGAL MPFR GMP Boost)
#add_definitions("-std=c++11")
set(CMAKE_CXX_STANDARD 14)
set(CMAKE_CXX_STANDARD_REQUIRED ON) 

set(GRAPH_BOOST_FLAG "-lboost_iostreams")
set(RANDOM_DEVICE_BOOST_FLAG "-lboost_random")
set( CMAKE_EXE_LINKER_FLAGS  "${CMAKE_EXE_LINKER_FLAGS} ${GRAPH_BOOST_FLAG} ${RANDOM_DEVICE_BOOST_FLAG}")
 
find_package(SBL)

if (SBL_FOUND)

  include(${SBL_USE_FILE}) 
  create_sbl_application(sbl-structural-motifs-chains-apurva)
  create_sbl_application(sbl-structural-motifs-chains-kpax)
  create_sbl_application(sbl-structural-motifs-conformations)

endif()
