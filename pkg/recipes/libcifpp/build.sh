mkdir build
cd build
cmake .. -DCMAKE_INSTALL_PREFIX=$PREFIX -DBUILD_SHARED_LIBS=ON -DCMAKE_BUILD_TYPE=Release
cmake --build .
ctest -C Release
cmake --install . --prefix $PREFIX
