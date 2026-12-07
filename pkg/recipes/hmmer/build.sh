#!/bin/sh

set -e -u -x

git clone https://github.com/EddyRivasLab/easel --branch develop

autoconf

./configure --prefix=${PREFIX}

make -j4
make install
(cd "${SRC_DIR}/easel" && make install)
