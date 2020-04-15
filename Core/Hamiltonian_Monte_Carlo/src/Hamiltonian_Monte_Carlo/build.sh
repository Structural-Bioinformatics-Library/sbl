#!/bin/sh
rm main.exe
IRRAM_INSTALL_PATH=/user/achevall/home/projects/proj-soft/IRRAM/iRRAM-master/installed
if [ "$USER" = "spion" ]; then
  IRRAM_INSTALL_PATH=$HOME/git/iRRAM/installed
fi

if [ `uname` != "Darwin" ]; then
  LINK_OPT="-Wl,-rpath='${ORIGIN}'"
fi

g++ HMC_Point_Generator.cpp -std=c++17 -I $IRRAM_INSTALL_PATH/include -L $IRRAM_INSTALL_PATH/lib $LINK_OPT -liRRAM -lmpfr -lgmp -lgmp -lm -lpthread -g -o main.exe

LD_LIBRARY_PATH=$IRRAM_INSTALL_PATH/lib
export LD_LIBRARY_PATH
./main.exe
