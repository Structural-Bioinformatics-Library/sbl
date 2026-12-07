#!/usr/bin/env python3

import sys
import numpy as np
from SBL import SBL_plots
#from SBL_plots import *


corr = []
corr_fn = sys.argv[1] # Correlation file, 4 columns: pdb_name, arity 25%, arity 75%, homologous structs
name = sys.argv[2] # Label
output_folder = sys.argv[3] # Output folder
with open(corr_fn) as corr_f:
    for line in corr_f:
        fields = line.split()
        corr.append(tuple([int(x) for x in fields[1:4]]))
        corr.append((int(fields[2]), int(fields[1]), int(fields[3])))

corr = np.array(corr)
for i in range(corr.shape[0]):
    corr[i,2] = np.log10(corr[i,2])
"""
SBL_plots.SBL_plots.barplot_2D_multiplicities(corr, "arity 25%", "arity 75%", "# homologs [log10]", "max homologous sequences", "max_hs_human.png", verbose=False, view=False, rule="max", square_matrix=True)
SBL_plots.SBL_plots.barplot_2D_multiplicities(corr, "arity 25%", "arity 75%", "# homologs [log10]", "median homologous sequences", "median_hs_human.png", verbose=False, view=False, rule="median", square_matrix=True)
"""

print("CORR", corr)
SBL_plots.SBL_plots.barplot_2D_multiplicities(corr, "arity 25%", "arity 75%", "# homologs [log10]", "max homologous sequences", f"{output_folder}/max_hs_{name}.png", verbose=False, view=False, rule="max", square_matrix=True, split_diag=False)
SBL_plots.SBL_plots.barplot_2D_multiplicities(corr, "arity 25%", "arity 75%", "# homologs [log10]", "median homologous sequences", f"{output_folder}/median_hs_{name}.png", verbose=False, view=False, rule="median", square_matrix=True, split_diag=False)
SBL_plots.SBL_plots.barplot_2D_multiplicities(corr, "arity 25%", "arity 75%", "# homologs [log10]", "average homologous sequences", f"{output_folder}/mean_hs_{name}.png", verbose=False, view=False, rule="mean", square_matrix=True, split_diag=False)
