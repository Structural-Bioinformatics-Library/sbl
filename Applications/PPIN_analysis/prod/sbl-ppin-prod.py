#!/usr/bin/env python3

from optparse import OptionParser

from SBL import SBL_PPIN_st_statistics
# from SBL_PPIN_st_statistics import SBL_PPIN_st_statistics sblppinstats
from SBL_PPIN_st_statistics import *

rvalues = [0.1, 0.3, 0.5]
rvalues = [0.5]
class Project:


    def __init__(self, options):
        self.options = options


    def run(self):
        odir = "prod"
        for r in rvalues:
            cmd = "../python/sbl-ppin-st-interpolation.py -g data/MINT-ppin-human-july-2019.in -s data/proteins-sources-example-5-entries.in -t data/proteins-targets-apoptosis-103-entries.in -r %s -o %s -1 -2 -3 -v" % (r,odir)
            print(cmd)
            os.system(cmd)

# https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.kendalltau.html
#  from scipy import stats
# >>> x1 = [12, 2, 1, 12, 2]
# >>> x2 = [1, 4, 7, 1, 0]
# >>> tau, p_value = stats.kendalltau(x1, x2)

    def stats(self):
        directories = os.popen( ("ls %s" % odir) )
        for iodir in directories:
            print("Directory:", dir)

            #logscale = False; show = False
            #proj = SBL_PPIN_st_statistics(iodir, iodir, logscale, show)

            ifn_scores = "%s/hit-scores-all-sorted.txt" % iodir
            src, tar, val = np.loadtxt(ifn_score, delimiter='\t', unpack=True)


    def run(self):
        if self.options.run:
            self.run()
        if self.options.stats:
            self.stats()


#options
#i################################################################################
parser = OptionParser()

parser.add_option("-r", "--run",  action="store_true", dest="run", default=False,  help="Run")
parser.add_option("-s", "--stats", action="store_true", dest="stats", default=False,  help="Stats")

(options, args) = parser.parse_args()

# pass the options to the main class
#proj = PPIN_st_statistics(options)
proj = SBL_PPIN_st_statistics(options.idir, options.odir, options.logscale, options.show)
proj.run_stats_plots()
