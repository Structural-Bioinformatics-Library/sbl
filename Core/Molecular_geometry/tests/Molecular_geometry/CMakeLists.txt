set(CMAKE_CXX_STANDARD 17)

add_definitions(-DCGAL_VERSION_GEQ_4_10)
find_package(CGAL COMPONENTS Core)
include_directories(${CGAL_INCLUDE_DIRS})

find_package(cifpp)

add_definitions(-DBOOST_PFTO=)
add_definitions(-DBOOST_SERIALIZATION_WINDUP_BOOL=1)
add_definitions(-DBOOST_ALL_DYN_LINK)
find_package(Threads)
find_package(Boost COMPONENTS regex program_options filesystem serialization system date_time iostreams random thread REQUIRED)

find_package(SBL)

if (SBL_FOUND)

  include(${SBL_USE_FILE})
  add_executable(test_Molecular_system_loader test_Molecular_system_loader.cpp)
  target_link_libraries(test_Molecular_system_loader cifpp::cifpp ${Boost_LIBRARIES})

endif()

configure_file("./data/1vfb.cif" "./data/1vfb.cif" COPYONLY)
configure_file("./data/1vfb.cif.gz" "./data/1vfb.cif.gz" COPYONLY)
configure_file("./data/1vfb.pdb" "./data/1vfb.pdb" COPYONLY)
configure_file("./data/1vfb.pdb.gz" "./data/1vfb.pdb.gz" COPYONLY)

configure_file("./data/6a5j.cif" "./data/6a5j.cif" COPYONLY)
configure_file("./data/1zir.cif.gz" "./data/1zir.cif.gz" COPYONLY)
