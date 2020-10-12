import re  #regular expressions
import sys #misc system
import os
import pdb
import shutil # python 3 only
import itertools

import matplotlib.pyplot as plt
import matplotlib.image as mplimg

from SBL import SBL_pytools
from SBL_pytools import SBL_pytools as sblpyt

from SBL import PALSE


class EMD_comparators:

#    def scatter_plot_unit_cost_flow(odir, if_suffix):
        # database = PALSE.PALSE_xml_DB()
        # database.load_from_directory(odir, (".*%s" % if_suffix))
        # unit_costs = database.get_all_data_values_from_database("transportation_plan/edge-to-unit-cost/item/second", float)[0]
        # flows = database.get_all_data_values_from_database("transportation_plan/edge-to-flow/item/second", float)[0]
    @staticmethod
    def scatter_plot_unit_cost_flow(unit_costs, flows, odir):
        total_cost = 0
        pdb.set_trace()
        for i in range(0, len(unit_costs)):
            total_cost += unit_costs[i]*flows[i]

        print("EMD_comparators: summary")
        print("Total cost:", total_cost)
        print("Total flow:", sum(flows))
        print("Normalized cost:", total_cost/sum(flows))

        plt.scatter(unit_costs, flows)
        plt.xlabel("Unit cost")
        plt.ylabel("Flow")
        plt.savefig( ("%s/scatter.png" % odir) )
        plt.show()

    # In general, a DB contains several files: do one plot per file
    @staticmethod
    def scatter_plot_unit_cost_flow_DB(odir, if_suffix):
        database = PALSE.PALSE_xml_DB()
        database.load_from_directory(odir, (".*%s" % if_suffix))
        unit_costs = database.get_all_data_values_from_database("transportation_plan/edge-to-unit-cost/item/second", float)
        flows = database.get_all_data_values_from_database("transportation_plan/edge-to-flow/item/second", float)

        for i in range(0, len(unit_costs)):
            EMD_comparators.scatter_plot_unit_cost_flow( unit_costs[i], flows[i], odir)

    @staticmethod
    def compare_weighted_points(sbl_exe_name, lp_solver, points1, weights1, points2, weights2,  odir):
        if os.path.exists(odir):
            os.system("rm -rf %s" % odir)
        os.system( ("mkdir %s" % odir) )

        # check executable exists and is visible
        sbl_exe_bin = shutil.which(sbl_exe_name)
        if sbl_exe_bin:
            print(("Using executable %s\n" % sbl_exe_bin))
            cmd = "%s --points-file %s --points-file %s -v -l -d %s" %\
                  (sbl_exe_bin, points1, points2, odir)
            if weights1 != None and weights2 != None:
                cmd += " --weights-file %s  --weights-file %s" % (weights1, weights2)
            cmd += " --lp-solver %s" % lp_solver
            print("Executing",cmd)
            os.system(cmd)

            cmd = "ls %s" % odir
            ofnames = os.popen(cmd).readlines()
            print("All output files:",ofnames)
            sblpyt.show_log_file(odir)
        else:
            print("Executable not found")

    # sbl-emd-graph-euclid.exe
    @staticmethod
    def compare_graphs(exe_sbl, points1, weights1, edges1, points2, weights2, edges2,\
                      constraints = False, algorithm = "reg",   edgeSelection = "min-cost",\
                      recursion = "refined"):

        odir = "results-graph-%s-%s-%s-%s" % (constraints, algorithm, edgeSelection, recursion)
        if os.path.exists(odir):
            os.system("rm -rf %s" % odir)
        os.system( ("mkdir %s" % odir) )

        # check executable exists and is visible
        exe_bin = shutil.which(exe_sbl)
        if exe_bin:
            print(("Using executable %s\n" % exe_bin))
            # nb: -o: beware of too long names
            cmd = "%s --vertex-points-file %s --vertex-points-file %s -v -l -d %s" %\
                  (exe_bin, points1, points2, odir)
            if weights1 != None and weights2 != None:
                cmd += " --vertex-weights-file %s  --vertex-weights-file %s" % (weights1, weights2)
            if edges1 != None and edges2 != None:
                cmd += " --edges-file %s  --edges-file %s" % (edges1, edges2)
            if constraints:
                cmd += " --with-connectivity-constraints --algorithm \"%s\" --edge-selection \"%s\" --recursion-mode \"%s\"" %\
                (algorithm, edgeSelection, recursion)

            print("Executing",cmd)

            os.system(cmd)
            #cmd = "ls %s" % odir
            #ofnames = os.popen(cmd).readlines()
            #print("All output files:",ofnames)

            # #find the log file and display log file
            sblpyt.show_log_file(odir)
            return odir

        else:
            print("Executable not found")
