import sys, numpy
import os
import re
import shutil
import pdb

from SBL import SBL_pytools
from SBL_pytools import SBL_pytools as sblpyt

class TG_builders:

    @staticmethod
    def build_transition_graph_fromDB(sbl_exe_name, minimaPoints, minimaEnergies,
                                   transitionPoints, transitionEnergies,
                                   samples2Mins, odir,
                                   weights = None, discardLoop = True):

        persistence = -1
        if os.path.exists(odir):
            os.system("rm -rf %s" % odir)
        os.system( ("mkdir %s" % odir) )

        # check executable exists and is visible
        sbl_exe_bin = shutil.which(sbl_exe_name)
        if not sbl_exe_bin:
            print("Executable not found")
            return

        cmd = "%s --from-DB --samples-to-mins %s \
                --points-file %s --energies %s --points-file %s --energies %s \
                --persistence-threshold %f \
                --directory %s --verbose --log" \
                % (sbl_exe_bin, samples2Mins, minimaPoints, minimaEnergies, transitionPoints, transitionEnergies, persistence, odir)
        if discardLoop:
            cmd += " --discard-loops"
        if weights:
            cmd += " --weights %s" % weights
        print(("Executing %s\n" % cmd))
        os.system(cmd)

        # nb: suffix is tg.xml or wtg.xml for weighted tg
        tg = sblpyt.find_file_in_output_directory("tg.xml", odir)
        return tg

    @staticmethod
    def build_transition_graph_from_minima(sbl_exe_name, confPoints, confEnergies,
                                           quenchedPoints, quenchedEnergies,
                                           samples2Mins, odir):

        if os.path.exists(odir):
            os.system("rm -rf %s" % odir)
        os.system( ("mkdir %s" % odir) )

        # check executable exists and is visible
        sbl_exe_bin = shutil.which(sbl_exe_name)
        print(sbl_exe_bin)
        if not sbl_exe_bin:
            print("Executable not found")
            return

        cmd = "%s --from-sampling \
                  --points-file %s --energies %s --points-file %s --energies %s --samples-to-mins %s \
                  --directory %s --verbose --log --num-neighbors 8" % \
                  (sbl_exe_bin, confPoints, confEnergies, quenchedPoints, quenchedEnergies, samples2Mins, odir)
        print(("Executing %s\n" % cmd))
        os.system(cmd)

        # nb: suffix is tg.xml or wtg.xml for weighted tg
        tg = sblpyt.find_file_in_output_directory("tg.xml", odir)
        return tg


    @staticmethod
    def build_transition_graph_from_sampling(sbl_exe_name, confPoints, confEnergies, odir):
        persistence = -1.

        if os.path.exists(odir):
            os.system("rm -rf %s" % odir)
        os.system( ("mkdir %s" % odir) )

        # check executable exists and is visible
        sbl_exe_bin = shutil.which(sbl_exe_name)
        print(sbl_exe_bin)
        if not sbl_exe_bin:
            print("Executable not found")
            return

        cmd = "%s --from-sampling \
        --points-file %s --energies %s --persistence-threshold %f \
              --directory %s --verbose --log --num-neighbors 8" \
              % (sbl_exe_bin,  confPoints, confEnergies, persistence, odir)
        print(("Executing %s\n" % cmd))
        os.system(cmd)

        # nb: suffix is tg.xml or wtg.xml for weighted tg
        tg = sblpyt.find_file_in_output_directory("tg.xml", odir)
        return tg
