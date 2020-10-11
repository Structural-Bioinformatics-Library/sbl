#!/usr/bin/python

#from SBL import TG_weights_from_normalized_boltzmann as TGNW
from SBL import TG_weights_from_normalized_boltzmann
from TG_weights_from_normalized_boltzmann import *

from SBL import EMD_comparators
from EMD_comparators import *

# Test1: plain EMD
def test1():

    weights1 = TG_weights_from_normalized_boltzmann.get_weights("../demos/data/bln69_energies_1.txt")
    weights2 = TG_weights_from_normalized_boltzmann.get_weights("../demos/data/bln69_energies_2.txt")

    odir = "results-samples-lp-solve"; solver = "lp_solve"
    EMD_comparators.compare_weighted_points("../demos/data/bln69_minima_1.txt", weights1, "../demos/data/bln69_minima_2.txt", weights2, solver, odir)
    EMD_comparators.scatter_plot_cost_flow(odir, "emd_engine.xml")

    odir = "results-samples-lp-clp"; solver = "clp"
    EMD_comparators.compare_weighted_points("../demos/data/bln69_minima_1.txt", weights1, "../demos/data/bln69_minima_2.txt", weights2, solver, odir)
    EMD_comparators.scatter_plot_cost_flow(odir, "emd_engine.xml")



test1()
# Test2: with connectivity constraints

def test2():
    odir = "results-graphs"

    # constraints = [True, False]
    # edges_sel = ["min-cost", "first-found"]
    # recursion = ["norec", "refined", "coarse"]

    constraints = [True, False]
    edges_sel = ["min-cost"]
    recursion = ["norec", "coarse"]

    weights1 = TG_weights_from_normalized_boltzmann.get_weights("../demos/data/bln69_energies_1.txt")
    weights2 = TG_weights_from_normalized_boltzmann.get_weights("../demos/data/bln69_energies_2.txt")


    for c in constraints:
        for e in edges_sel:
            for r in recursion:
                odir = EMD_comparators.compare_graphs("../demos/data/bln69_minima_1.txt", weights1, "../demos/data/bln69_edges_1.txt",\
                                                      "../demos/data/bln69_minima_2.txt", weights2, "../demos/data/bln69_edges_2.txt", \
                                                      constraints = c,  edgeSelection = e, recursion = r)
                print("Output dir:", odir)
                EMD_comparators.scatter_plot_cost_flow(odir, "emd_engine.xml")
