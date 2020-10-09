#!/usr/bin/python

from SBL import TG_weights_from_normalized_boltzmann
from TG_weights_from_normalized_boltzmann import *

from SBL import EL_comparators
from EL_comparators import *


def test_himmelblau(connectivityConstraints):
    metric = "euclid"
    odir = EL_comparators.compare(metric,  "../demos/data/himmelbleau_tg.xml",
                                  "../demos/data/himmelbleau_transition_graph_noisy.xml",  connectivityConstraints)
    EL_comparators.scatter_plot_cost_flow(odir, "emd_engine.xml")
    EL_comparators.scatter_plot_cost_flow(odir, "emd_engine_symmetric.xml")
    EL_comparators.plot_transportation_plans("euclid", "tmp-results-euclid")


test_himmelblau(False)
test_himmelblau(True)
