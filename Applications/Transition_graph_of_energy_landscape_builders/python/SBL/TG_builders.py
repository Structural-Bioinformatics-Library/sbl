import sys, numpy
import os
import re
import shutil

class TG_builders:

    @staticmethod
    def build_transition_graph_fromDB(metric, minimaPoints, minimaEnergies,
                                   transitionPoints, transitionEnergies,
                                   samples2Mins, odir = "tmp-results-tg-db",
                                   weights = None, discardLoop = True):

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
    def build_transition_graph_from_minima(metric, confPoints, confEnergies,
                                           quenchedPoints, quenchedEnergies,
                                           samples2Mins, odir = "tmp-results-tg-minima"):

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
