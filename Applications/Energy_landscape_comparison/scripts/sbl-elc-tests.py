#!/usr/bin/env python3

#from SBL import TG_weights_from_normalized_boltzmann
#from TG_weights_from_normalized_boltzmann import *

from SBL import TG_builders
from TG_builders import *

from SBL import EL_comparators
from EL_comparators import *


def cmp_himmelblau(connectivityConstraints):
    tg1 = "../demos/data/himmelbleau_tg.xml"
    tg2 = "../demos/data/himmelbleau_transition_graph_noisy.xml"
    metric = "euclid"

    odir = EL_comparators.compare(metric,  tg1, tg2, symmetric=False, connectivityConstraints = connectivityConstraints)
    EL_comparators.scatter_plot_cost_flow(odir, "emd_engine.xml")
    #EL_comparators.scatter_plot_cost_flow(odir, "emd_engine_symmetric.xml") # requries the symmetric calculation
    EL_comparators.plot_transportation_plans("euclid", "tmp-results-euclid")


# std EMD:  we expect symmetry
cmp_himmelblau(False)

# cmp_himmelblau(True)

def prep_data_bln():

    tg1 = TG_builders.build_transition_graph_fromDB("lrmsd", "../demos/data/bln69_database_minima_conformations_1.txt",\
                                    "../demos/data/bln69_database_minima_energies_1.txt",\
                                    "../demos/data/bln69_database_transitions_conformations_1.txt",\
                                    "../demos/data/bln69_database_transitions_energies_1.txt",\
                                    "../demos/data/bln69_database_transitions_1.txt",\
                                     "tmp-results-tg-1",\
                                    "../demos/data/bln69_database_minima_weights_1.txt")
    print(tg1)
    tg2 = TG_builders.build_transition_graph_fromDB("lrmsd", "../demos/data/bln69_database_minima_conformations_2.txt",\
                                    "../demos/data/bln69_database_minima_energies_2.txt",\
                                    "../demos/data/bln69_database_transitions_conformations_2.txt",\
                                    "../demos/data/bln69_database_transitions_energies_2.txt",\
                                    "../demos/data/bln69_database_transitions_2.txt",\
                                     "tmp-results-tg-2",\
                                    "../demos/data/bln69_database_minima_weights_2.txt")
    print(tg2)


def comp_bln(connectivityConstraints):
    metric = "lrmsd"
    tg1 = "tmp-results-tg-1/sbl-tg-builder-lrmsd__tg.xml"
    tg2 = "tmp-results-tg-2/sbl-tg-builder-lrmsd__tg.xml"

    odir = EL_comparators.compare(metric,  tg1, tg2, connectivityConstraints = connectivityConstraints)
    EL_comparators.scatter_plot_cost_flow(odir, "emd_engine.xml")
    EL_comparators.scatter_plot_cost_flow(odir, "emd_engine_symmetric.xml")
    #EL_comparators.plot_transportation_plans("euclid", "tmp-results-euclid")

#comp_bln(False)
#comp_bln(True)
