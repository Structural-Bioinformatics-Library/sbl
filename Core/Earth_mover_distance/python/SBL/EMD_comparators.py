import re  #regular expressions
import sys #misc system
import os
import pdb
import shutil # python3 3 only
import itertools

import matplotlib.pyplot as plt
import matplotlib.image as mplimg

from SBL import SBL_pytools
from SBL_pytools import SBL_pytools as sblpyt

from SBL import PALSE


class EMD_comparators:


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

        odir = "results-graph-cons-%s-algo-%s-edgeS-%s--rec-%s" % (constraints, algorithm, edgeSelection, recursion)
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

    # Scatter plot, given 2 lists of unit_costs and flows along these edges
    @staticmethod
    def scatter_plot_unit_cost_flow(unit_costs, flows, odir):
        if len(unit_costs) != len(flows):
            sys.exit("Lists unit_costs and flows must be of the same size")

        total_cost = 0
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


    # tplan_suffix : transportation_plan.dot transportation_plan_symmetric.dot
    @staticmethod
    def plot_transportation_plan(odir, tplan_suffix):
        fname_tp = sblpyt.find_file_in_output_directory(tplan_suffix, odir)

        # dot_fname = os.path.split(tp)[0]
        fname_pdf = re.sub(".dot", ".pdf", fname_tp)
        cmd = "dot %s -Tpdf -o %s" % (fname_tp, fname_pdf);  os.system(cmd)

        sblpyt.convert_pdf_to_png(fname_pdf, 100)
        fname_png = re.sub(".pdf", ".png", fname_pdf)
        sblpyt.show_image(fname_png)
        # images = ["tp-AB.png", "tp-BA.png"]
        # print("Images", images)
        # sblpyt.show_row_n_images(images, 100)
