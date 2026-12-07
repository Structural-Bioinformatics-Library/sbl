mkdir build
cd build

cmake .. \
      -G 'Ninja' \
      -DCMAKE_INSTALL_PREFIX="${PREFIX}" \
      -DBUILD_SHARED_LIBS=ON \
      -DBOOST_REGEX_STANDALONE=ON \
      -DBUILD_TESTING=ON \
      -DENABLE_TESTING=ON \
      -DCMAKE_BUILD_TYPE=Release \
      -DCMAKE_INSTALL_LIBDIR=lib

cmake --build .
ctest -C Release
cmake --install . --prefix $PREFIX
