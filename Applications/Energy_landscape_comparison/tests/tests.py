#!/usr/bin/python3

#from SBL import TG_weights_from_normalized_boltzmann as TGNW
from SBL import TG_weights_from_normalized_boltzmann
from TG_weights_from_normalized_boltzmann import *

from SBL import TG_builders
from TG_builders import *

from SBL import EMD_comparators
from EMD_comparators import *

from SBL import EL_comparators
from EL_comparators import *

def cmp_landscapes(sbl_exe_name, tg1, tg2, lp_solver, symmetric, connectivityConstraints, plot_tp=False):
    odir = EL_comparators.compare(sbl_exe_name, tg1, tg2, lp_solver, symmetric, connectivityConstraints)

    EMD_comparators.scatter_plot_unit_cost_flow_DB(odir, "emd_engine.xml")
    if symmetric:
        EMD_comparators.scatter_plot_unit_cost_flow_DB(odir, "emd_engine_symmetric.xml")

    if (plot_tp):
        EMD_comparators.plot_transportation_plan(odir, "transportation_plan.dot")
        if symmetric:
            EMD_comparators.plot_transportation_plan(odir, "transportation_plan_symmetric.dot")

def test_himmelblau():
    sbl_exe_name = "sbl-energy-landscape-comparison-euclid.exe"

    tg1 = "../demos/data/himmelbleau_tg.xml"
    tg2 = "../demos/data/himmelbleau_transition_graph_noisy.xml"

    lp_solver = "clp"
    symmetric = True
    connectivityConstraints = False

    cmp_landscapes(sbl_exe_name, tg1, tg2, lp_solver, symmetric, connectivityConstraints, True)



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




def test_bln():
    sbl_exe_name = "sbl-energy-landscape-comparison-lrmsd.exe"
    tg1 = "tmp-results-tg-1/sbl-tg-builder-lrmsd__tg.xml"
    tg2 = "tmp-results-tg-2/sbl-tg-builder-lrmsd__tg.xml"

    # this is EDM
    lp_solver = "clp"
    symmetric = True
    connectivityConstraints = False

    # with connectivity constraints
    lp_solver = "clp"
    symmetric = True
    connectivityConstraints = False

    cmp_landscapes(sbl_exe_name, tg1, tg2, lp_solver, symmetric, connectivityConstraints, False)

# test_himmelblau()
prep_data_bln()
test_bln()
