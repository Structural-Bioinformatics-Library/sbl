#!/bin/bash

rm -fr build
mkdir build
cd build

export LP_SOLVE=${PREFIX}/bin/lp_solve

if [ `uname` = "Darwin" ]; then
    cmake .. \
      -DCMAKE_INSTALL_PREFIX="${PREFIX}" -DSBL_APPLICATIONS=ON -DCMAKE_OSX_DEPLOYMENT_TARGET=10.12
else
    cmake .. \
      -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX="${PREFIX}" -DSBL_APPLICATIONS=ON
fi

#make -j${CPU_COUNT}
make -j4
make install

cd ..
chmod -R +r ${PREFIX}/bin 
export PYTHONPATH=./python
rm -fr ${PREFIX}/share/doc/SBL
mkdir ${PREFIX}/tmpdoc
python3 ./scripts/sbl-doc-manager.py -w ${PREFIX}/../work/ -d ${PREFIX}/tmpdoc
mv ${PREFIX}/tmpdoc/share/doc/SBL ${PREFIX}/share/doc
rm -fr ${PREFIX}/tmpdoc
chmod -R +r ${PREFIX}/bin 
