#!/usr/bin/python

#from SBL import TG_weights_from_normalized_boltzmann as TGNW
from SBL import TG_weights_from_normalized_boltzmann
from TG_weights_from_normalized_boltzmann import *

from SBL import EMD_comparators
from EMD_comparators import *


# Test1: plain EMD, 2D
def test0():
    odir = "results-test2d"
    exe_sbl = "sbl-emd-wp-euclid.exe"
    lp_solver = "clp"
    EMD_comparators.compare_weighted_points(exe_sbl, lp_solver,
                                            "../demos/data/test2d_points1.txt", "../demos/data/test2d_weights1.txt",
                                            "../demos/data/test2d_points2.txt", "../demos/data/test2d_weights2.txt",
                                            odir)
    EMD_comparators.scatter_plot_unit_cost_flow_DB(odir, "emd_engine.xml")
    EMD_comparators.plot_transportation_plan(odir, "transportation_plan.dot")


# Test1: plain EMD
def test1():

    weights1 = TG_weights_from_normalized_boltzmann.get_weights("../demos/data/bln69_energies_1.txt")
    weights2 = TG_weights_from_normalized_boltzmann.get_weights("../demos/data/bln69_energies_2.txt")
    exe_sbl = "sbl-emd-wp-lrmsd.exe"

    lp_solver = "lp_solve"
    odir = "results-samples-lp-solve"
    EMD_comparators.compare_weighted_points(exe_sbl, lp_solver,
                                            "../demos/data/bln69_minima_1.txt", weights1,
                                            "../demos/data/bln69_minima_2.txt", weights2, odir)
    EMD_comparators.scatter_plot_unit_cost_flow_DB(odir, "emd_engine.xml")

    lp_solver = "clp"
    odir = "results-samples-lp-solve"
    EMD_comparators.compare_weighted_points(exe_sbl, lp_solver,
                                            "../demos/data/bln69_minima_1.txt", weights1,
                                            "../demos/data/bln69_minima_2.txt", weights2, odir)
    EMD_comparators.scatter_plot_unit_cost_flow_DB(odir, "emd_engine.xml")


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

    exe_sbl = "sbl-emd-graph-euclid.exe"
    for c in constraints:
        for e in edges_sel:
            for r in recursion:
                odir = EMD_comparators.compare_graphs(exe_sbl,
                                                      "../demos/data/bln69_minima_1.txt", weights1, "../demos/data/bln69_edges_1.txt",\
                                                      "../demos/data/bln69_minima_2.txt", weights2, "../demos/data/bln69_edges_2.txt", \
                                                      constraints = c,  edgeSelection = e, recursion = r)
                print("Output dir:", odir)
                EMD_comparators.scatter_plot_unit_cost_flow_DB(odir, "emd_engine.xml")


test0()
#test1()
#test2()
