#!/bin/bash

mkdir $PREFIX/include
LANG=C perl -i -pe "s@include <Eigen@include <eigen3/Eigen@" include/LBFGS.h
LANG=C perl -i -pe "s@include <Eigen@include <eigen3/Eigen@" include/LBFGS/*.h
cp include/*.h $PREFIX/include
cp -a include/LBFGS $PREFIX/include
