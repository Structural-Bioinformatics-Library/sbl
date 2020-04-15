cmake_minimum_required (VERSION 2.6)
project (HMC)

set(IRRAM_INSTALL_PATH "/user/achevall/home/projects/proj-soft/IRRAM/iRRAM-master/installed")
FIND_PACKAGE( Boost COMPONENTS program_options REQUIRED )

include_directories (${IRRAM_INSTALL_PATH}/include)
INCLUDE_DIRECTORIES( ${Boost_INCLUDE_DIR} )
link_directories(${IRRAM_INSTALL_PATH}/lib)
add_executable(HMC_Point_Generator HMC_Point_Generator.cpp)
target_link_libraries(HMC_Point_Generator iRRAM mpfr gmp)
TARGET_LINK_LIBRARIES(HMC_Point_Generator LINK_PUBLIC ${Boost_LIBRARIES} )
