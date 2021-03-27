
import re  #regular expressions
import sys #misc system
import os
import pdb
import shutil # python3 3 only

import matplotlib.pyplot as plt
import matplotlib.image as mplimg

from SBL import SBL_pytools
from SBL_pytools import SBL_pytools as sblpyt

from SBL import PALSE

class EL_comparators:

    # A function to run the calculation
    @staticmethod
    def compare(sbl_exe_name,
                transGraph1, transGraph2, lp_solver = None, symmetric = True, connectivityConstraints = False):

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
        if lp_solver:
            cmd += " --lp-solver %s" % lp_solver
        print("Executing", cmd)
        pdb.set_trace()
        os.system(cmd)

        cmd = "ls %s" % odir
        ofnames = os.popen(cmd).readlines()
        print( ("All output files in %s:" % odir),ofnames)

        #find the log file and display log file
        #sblpyt.show_log_file(odir)
        return odir
