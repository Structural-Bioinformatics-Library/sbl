

# (stiffness) generating the matrices and heat map plots for a given dataset and a given ncov stiffness value
NB: by default, results in exp-stiffness-matrix

./sblprod-spectrus-stiffness-matrix.py --dataset gluco --ncov-stiff-value 1
./sblprod-spectrus-stiffness-matrix.py --dataset gluco --ncov-stiff-value 50

# (comparing the 3 modes) for a given dataset:
./sblprod-spectrus-compare-DM-ENM-DMDSSP.py --datasets gluco

# (MSA)
./sblprod-spectrus-MSA.py --dataset fusion
