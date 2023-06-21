#!/bin/bash

rm -fr build
mkdir build
cd build

export LP_SOLVE=${PREFIX}/bin/lp_solve

# unary_function is required by boost and seqan, but xcode does not provide it by defaults
# to enable it, set this flag : _LIBCPP_ENABLE_CXX17_REMOVED_UNARY_BINARY_FUNCTION

if [ `uname` = "Darwin" ]; then
    cmake .. \
      -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX="${PREFIX}" -DSBL_APPLICATIONS=ON -D_LIBCPP_ENABLE_CXX17_REMOVED_UNARY_BINARY_FUNCTION
    make
else
    cmake .. \
      -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX="${PREFIX}" -DSBL_APPLICATIONS=ON
    make
fi

make install
