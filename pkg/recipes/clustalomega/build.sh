#!/bin/bash


## Configure

./configure --prefix=${PREFIX} CFLAGS="-I${PREFIX}/include -I${PWD}/src" LDFLAGS="-L${PREFIX}/lib"

## Build and install
make -j4 install
