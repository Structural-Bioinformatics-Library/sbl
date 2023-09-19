

# (stiffness) generating the matrices and heat map plots for a given dataset and a given ncov stiffness value
NB: by default, results in exp-stiffness-matrix

./sblprod-spectrus-stiffness-matrix.py --dataset gluco --ncov-stiff-value 1
./sblprod-spectrus-stiffness-matrix.py --dataset gluco --ncov-stiff-value 50

# (comparing the 3 modes) for a given dataset:
./sblprod-spectrus-compare-DM-ENM-DMDSSP.py --datasets gluco

# (MSA)
./sblprod-spectrus-MSA.py --dataset fusion

# For running the stiffness experiments

```
cd ${SBL_DIR}/Applications/Spectrus/prod
rm -rf test_ncov_*
for ncov in "0.01" "0.1" "0.5" "1" "5" "10" "25" "50" "75" "100" "1000" "10000"; do python3 sblprod-spectrus-stiffness-matrix.py --dataset gluco --ncov-stiff-value ${ncov} --odir test_ncov_${ncov}; done
```

# For analyzing the progression of the score as a function of k

```
EXP= # one of the experiments you have run: test_ncov_XXX TEST WITH: XXX=0.01 (score is broken, too much uncertainty), XXX=1 (borderline) , XXX=100 (no divergence)
cd ${SBL_DIR}/Applications/Spectrus/prod/${EXP}
paste -d , results_gluco_DM_DSSP_*/best_scores.csv | awk 'BEGIN{FS=","}{for (i=1;i<=NF;i++) {if (i%5==4) {printf "%s ", $i}}; print ""}' > res.txt
gnuplot > plot for [n=1:100] 'res.txt' u n w lines ls n%10 t ""
```


# Visual analysis: maps cluster id on occupancy in a new pdb
Example for ncov 1, and other stiffnesses 80 and 80
CHECK THESE RESIDUES : 108, 153, 332

```
EXP=test_ncov_1 # one of the experiments you have run: test_ncov_XXX TEST WITH: XXX=0.01 (score is broken, too much uncertainty), XXX=1 (borderline) , XXX=100 (no divergence)
python3 ${SBL_DIR}/Applications/Spectrus/scripts/plot_on_occupancy.py {SBL_DIR}/Applications/Spectrus/data/datasets/glucosamine_kinase/AF-Q9UJ70-F1-model_v4.pdb ${SBL_DIR}/Applications/Spectrus/prod/${EXP}/results_gluco_DM_DSSP_80.0_80.0_*/cluster_3.txt > try_80_80_1.pdb
vmd try_80_80_1.pdb  # Then representation -> occupancy, etc
```
