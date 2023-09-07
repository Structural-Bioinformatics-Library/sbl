

# (stiffness) generating the matrices and heat map plots for a given dataset and a given ncov stiffness value
NB: by default, results in exp-stiffness-matrix

./sblprod-spectrus-stiffness-matrix.py --dataset gluco --ncov-stiff-value 1
./sblprod-spectrus-stiffness-matrix.py --dataset gluco --ncov-stiff-value 50

# (modes) to compare the 3 modes on a given datasete
./sblprod-spectrus-compare-DM-ENM-DMDSSP.py --datasets gluco
