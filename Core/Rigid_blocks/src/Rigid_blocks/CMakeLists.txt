project(Space_filling_model_surface_volume)

cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS ESBTL CGAL MPFR GMP Boost)
#set(SBL_USE_OPT_LIBS MPFI)

#set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -pg")

#for boost::xml_oarchive
# SET(CMAKE_FIND_LIBRARY_SUFFIXES ".a")
# SET(BUILD_SHARED_LIBRARIES OFF)
set(GRAPH_BOOST_FLAG "-lboost_iostreams")
set(RANDOM_DEVICE_BOOST_FLAG "-lboost_random")
set( CMAKE_EXE_LINKER_FLAGS  "${CMAKE_EXE_LINKER_FLAGS} ${GRAPH_BOOST_FLAG} ${RANDOM_DEVICE_BOOST_FLAG}")
 
find_package(SBL)

if (SBL_FOUND)

  include(${SBL_USE_FILE}) 
  create_sbl_application(sbl-structural-motifs-chains-apurva)
  create_sbl_application(sbl-structural-motifs-chains-kpax)
  create_sbl_application(sbl-structural-motifs-random)
  create_sbl_application(sbl-structural-motifs-conformations)

endif()
