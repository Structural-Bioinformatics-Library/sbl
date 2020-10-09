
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

class EMD_comparators:

    @staticmethod
    def scatter_plot_cost_flow(odir, if_suffix):
        database = PALSE.PALSE_xml_DB()
        database.load_from_directory(odir, (".*%s" % if_suffix))
        costs = database.get_all_data_values_from_database("transportation_plan/edge-to-cost/item/second", float)[0]
        flows = database.get_all_data_values_from_database("transportation_plan/edge-to-flow/item/second", float)[0]

        print("Total cost:", sum(costs))
        print("Total flow:", sum(flows))
        print("\nNormalized cost:", sum(costs)/sum(flows))

        plt.scatter(costs, flows)
        plt.xlabel("Cost")
        plt.ylabel("Flow")
        plt.show()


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

    @staticmethod
    def buildTransitionGraphFromDB(metric, minimaPoints, minimaEnergies, transitionPoints, transitionEnergies, samples2Mins, odir = "tmp-results-tg-db", weights = None, discardLoop = True):

        if os.path.exists(odir):
            os.system("rm -rf %s" % odir)
        os.system( ("mkdir %s" % odir) )

        # check executable exists and is visible
        exe = shutil.which("sbl-tg-builder-%s.exe" % metric)
        if not exe:
            print("Executable not found")
            return

        cmd = "sbl-tg-builder-%s.exe --from-DB --samples-to-mins %s \
                --points-file %s --energies %s --points-file %s --energies %s \
                --directory %s --verbose --log" \
                % (metric, samples2Mins, minimaPoints, minimaEnergies, transitionPoints, transitionEnergies, odir)
        if discardLoop:
            cmd += " --discard-loops"
        if weights:
            cmd += " --weights %s" % weights
        print(("Executing %s\n" % cmd))
        os.system(cmd)
        if os.path.isfile("%s/sbl-tg-builder-%s__tg.xml" % (odir, metric)):
            return "%s/sbl-tg-builder-%s__tg.xml" % (odir, metric)
        else:
            print("Something went wrong during TG build and there is no output TG")
            return None

    @staticmethod
    def buildTransitionGraphFromMinima(metric, confPoints, confEnergies, quenchedPoints, quenchedEnergies, samples2Mins, odir = "tmp-results-tg-minima"):

        if os.path.exists(odir):
            os.system("rm -rf %s" % odir)
        os.system( ("mkdir %s" % odir) )

        # check executable exists and is visible
        exe = shutil.which("sbl-tg-builder-%s.exe" % metric)
        if not exe:
            print("Executable not found")
            return

        cmd = "sbl-tg-builder-%s.exe --from-sampling \
                  --points-file %s --energies %s --points-file %s --energies %s --samples-to-mins %s \
                  --directory %s" \
                  % (metric, confPoints, confEnergies, quenchedPoints, quenchedEnergies, samples2Mins, odir)
        print(("Executing %s\n" % cmd))
        os.system(cmd)
        if os.path.isfile("%s/sbl-tg-builder-%s__weighted_transition_graph.xml" % (odir, metric)):
            return "%s/sbl-tg-builder-%s__weighted_transition_graph.xml" % (odir, metric)
        else:
            print("Something went wrong during TG build and there is no output TG")
            return None

    # A function to run the calculation
    @staticmethod
    def compare(metric, transGraph1, transGraph2, symmetric = True, connectivityConstraints = True):

        odir = "tmp-results-%s" % metric
        if os.path.exists(odir):
            os.system("rm -rf %s" % odir)
        os.system( ("mkdir %s" % odir) )

        # check executable exists and is visible
        exe = shutil.which("sbl-energy-landscape-comparison-%s.exe" % metric)
        if not exe:
            print("Executable not found")
            return


        print(("Using executable %s\n" % exe))
        cmd = "sbl-energy-landscape-comparison-%s.exe --transition-graph %s --transition-graph %s \
                  --directory %s  --log " \
                  % (metric, transGraph1, transGraph2, odir)
        if symmetric:
            cmd += " --symmetric-mode "
        if connectivityConstraints:
            cmd += " --with-connectivity-constraints "
        print("Executing", cmd)
        os.system(cmd)

        cmd = "ls %s" % odir
        ofnames = os.popen(cmd).readlines()
        print( ("All output files in %s:" % odir),ofnames)

        #find the log file and display log file
        #sblpyt.show_log_file(odir)
        return odir
