mkdir build
cd build
cmake .. -DCMAKE_INSTALL_PREFIX=$PREFIX -DBUILD_SHARED_LIBS=ON
cmake --build . --config Release
ctest -C Release
cmake --install . --prefix $PREFIX
