#!/bin/bash

# Script to automatically run the PPIN experiments
# for all source files in the given directory
# Input: 
#	The directory with the source files to be used
# Output: 
#	For each source file it will generate a directory
#	with the results from the experiment.

for f in $1/*.in; do
	tmp=${f##*/}
	dir=${tmp%.*}
	mkdir $dir
	sbl-ppin-st-interpolation.py -g ../data/MINT-ppin-human-july-2019-weighted.in -p ../data/pathways/ -s $f -t ../data/proteins-targets-apoptosis-103-entries.in -r 0.01 0.1 0.2 0.3 -m ST-TS -1 -2 -3 -o $dir
done
