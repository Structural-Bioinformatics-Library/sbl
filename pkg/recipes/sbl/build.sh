#!/bin/bash

rm -fr build
mkdir build
cd build

export LP_SOLVE=${PREFIX}/bin/lp_solve

if [ `uname` = "Darwin" ]; then
    cmake .. \
      -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX="${PREFIX}" -DSBL_APPLICATIONS=ON -DCMAKE_OSX_DEPLOYMENT_TARGET=11.3
    make -j6
else
    cmake .. \
      -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX="${PREFIX}" -DSBL_APPLICATIONS=ON
    make
fi

make install
