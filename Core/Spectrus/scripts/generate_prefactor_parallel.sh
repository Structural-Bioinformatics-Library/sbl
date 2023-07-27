#! /usr/bin/bash

program=/home/juherrma/sbl/Core/Spectrus/src/Spectrus/build/sbl-generate-prefactor.exe

$program --min_k 2 --max_k 6 -o pref1.csv &
$program --min_k 6 --max_k 11 -o pref2.csv &
$program --min_k 11 --max_k 16 -o pref3.csv &
$program --min_k 16 --max_k 21 -o pref4.csv &

wait

head -n 1 pref1.csv > prefactors.csv
for f in pref?.csv; do tail -n +2 $f >> prefactors.csv; done;
