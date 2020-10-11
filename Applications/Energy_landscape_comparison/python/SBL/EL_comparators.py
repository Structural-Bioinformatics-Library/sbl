
import re  #regular expressions
import sys #misc system
import os
import pdb
import shutil # python 3 only

import matplotlib.pyplot as plt
import matplotlib.image as mplimg

from SBL import SBL_pytools
from SBL_pytools import SBL_pytools as sblpyt

from SBL import PALSE

class EL_comparators:

    # @staticmethod
    # def scatter_plot_cost_flow(odir, if_suffix):
    #     database = PALSE.PALSE_xml_DB()
    #     database.load_from_directory(odir, (".*%s" % if_suffix))
    #     costs = database.get_all_data_values_from_database("transportation_plan/edge-to-cost/item/second", float)[0]
    #     flows = database.get_all_data_values_from_database("transportation_plan/edge-to-flow/item/second", float)[0]

    #     print("Total cost:", sum(costs))
    #     print("Total flow:", sum(flows))
    #     print("\nNormalized cost:", sum(costs)/sum(flows))

    #     plt.scatter(costs, flows)
    #     plt.xlabel("Cost")
    #     plt.ylabel("Flow")
    #     plt.show()


    @staticmethod
    def plot_transportation_plans(metric, odir):
        tp_AB = sblpyt.find_file_in_output_directory(odir, "")

        of_AB = "sbl-energy-landscape-comparison-%s__transportation_plan.dot" % metric
        of_BA = "sbl-energy-landscape-comparison-%s__transportation_plan_symmetric.dot" % metric

        cmd_AB = "dot %s/%s -Tpdf -o tp-AB.pdf" % (odir, of_AB); os.system(cmd_AB)
        cmd_BA = "dot %s/%s -Tpdf -o tp-BA.pdf" % (odir, of_BA); os.system(cmd_BA)

        sblpyt.convert_pdf_to_png("tp-AB.pdf", 100)
        sblpyt.convert_pdf_to_png("tp-BA.pdf", 100)

        images = ["tp-AB.png", "tp-BA.png"]
        print("Images", images)
        sblpyt.show_row_n_images(images, 100)


    # A function to run the calculation
    @staticmethod
    def compare(sbl_exe_name, lp_solver,
                transGraph1, transGraph2, symmetric = True, connectivityConstraints = True):

        odir = "tmp-results-sym-%s-cc-%s" % (symmetric, connectivityConstraints)
        if os.path.exists(odir):
            os.system("rm -rf %s" % odir)
        os.system( ("mkdir %s" % odir) )

        # check executable exists and is visible
        sbl_exe_bin = shutil.which(sbl_exe_name)
        if not sbl_exe_bin:
            print("Executable not found")
            return


        print(("Using executable %s\n" % sbl_exe_bin))
        cmd = "%s --transition-graph %s --transition-graph %s --directory %s  -o --log " \
                  % (sbl_exe_bin, transGraph1, transGraph2, odir)
        if symmetric:
            cmd += " --symmetric-mode "
        if connectivityConstraints:
            cmd += " --with-connectivity-constraints "
        cmd += " --lp-solver %s" % lp_solver
        print("Executing", cmd)
        os.system(cmd)

        cmd = "ls %s" % odir
        ofnames = os.popen(cmd).readlines()
        print( ("All output files in %s:" % odir),ofnames)

        #find the log file and display log file
        #sblpyt.show_log_file(odir)
        return odir
