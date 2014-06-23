include_directories(${BLN_DIR}/include)

add_definitions(-Df2cFortran)
add_definitions(-DBLN_DIMENSION=207)
enable_language(Fortran)

add_library (BLN STATIC ${BLN_DIR}/src/intcoords.f90
${BLN_DIR}/src/BLN0.f90 ${BLN_DIR}/src/dprand.f) 

