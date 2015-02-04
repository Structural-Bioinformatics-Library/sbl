cmake_minimum_required(VERSION 2.6)

find_package(SBL)
set(SBL_USE_LIBS CGAL BLN Ipopt Boost Eigen)

if (SBL_FOUND)

  if(WITH_PROFILING)
    set(CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} -pg")  
    add_definitions(-pg -g)
  endif()
  if(ACCEPT_METROPOLIS_WITH_RANGE)
    add_definitions(-DACCEPT_METROPOLIS_WITH_RANGE)
  endif()

  include( ${SBL_USE_FILE} )

  create_single_source_sbl_application(assesment-landscape-explorer-BLN)
  create_single_source_sbl_application(convert-bin2txt)
  create_single_source_sbl_application(trrt-BLN)
  create_single_source_sbl_application(stratified-trrt-BLN)
  create_single_source_sbl_application(basin-hopping-BLN)
  create_single_source_sbl_application(hybrid-TRRT-BH-BLN)
  create_single_source_sbl_application(generate-energy-neighborhood-profiles)
  create_single_source_sbl_application(generate-random-points)
  create_single_source_sbl_application(compare-acceptance-tests)

endif()

