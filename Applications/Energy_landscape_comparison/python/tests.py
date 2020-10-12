#!/usr/bin/python

#from SBL import TG_weights_from_normalized_boltzmann as TGNW
from SBL import TG_weights_from_normalized_boltzmann
from TG_weights_from_normalized_boltzmann import *

from SBL import EMD_comparators
from EMD_comparators import *

from SBL import EL_comparators
from EL_comparators import *

#sbl_exe_name = "sbl-energy-landscape-comparison-lrmsd.exe"
sbl_exe_name = "sbl-energy-landscape-comparison-lrmsd.exe"
lp_solver = "clp"

odir = EL_comparators.compare(sbl_exe_name,  lp_solver,
                              "../demos/data/himmelbleau_tg.xml",
                              "../demos/data/himmelbleau_transition_graph_noisy.xml",
                              symmetric = False, connectivityConstraints = False)
EMD_comparators.scatter_plot_unit_cost_flow_DB(odir, "emd_engine.xml")
EMD_comparators.scatter_plot_unit_cost_flow_DB(odir, "emd_engine_symmetric.xml")
#EL_comparators.plot_transportation_plans("euclid", "tmp-results-euclid")
