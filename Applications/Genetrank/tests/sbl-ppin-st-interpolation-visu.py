#!/usr/bin/env python33

from optparse import OptionParser

from SBL import SBL_PPIN_experiment_analysis
# from SBL_PPIN_st_statistics import SBL_PPIN_st_statistics sblppinstats
from SBL_PPIN_experiment_analysis import *

#options
#i################################################################################
parser = OptionParser()

parser.add_option("-i", "--idir", dest="idir", metavar="FILE", help="Input directory")
parser.add_option("-o", "--odir", dest="odir", metavar="FILE", help="Output directory")
parser.add_option("-l", "--logscale", action="store_true", dest="logscale", default=False,  help="Boolean to plot the y-axis in log scale")

parser.add_option("-s", "--show", action="store_true", dest="show", default=False,  help="Show plots")

(options, args) = parser.parse_args()

# pass the options to the main class
#proj = PPIN_st_statistics(options)
proj = PPIN_st_statistics(options.idir, options.odir, options.logscale, options.show)
proj.run_stats_plots()
