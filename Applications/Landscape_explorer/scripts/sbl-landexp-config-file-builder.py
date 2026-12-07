#! /usr/bin/env python3

# script to build configuration files, input of explorer
# algorithms

import os
import pdb
import sys
import re
from SBL.Batch_manager import *
from optparse import OptionParser

def getenv_or_die(name):
    if not(name in os.environ.keys()):
        sys.exit(("The env. %s must be defined. exiting." % name))
    else:
        return os.environ.get(name)    

#configuration options
class Landscape_explorer_configuration_file_builder:

    def ftoa(self, num):
  
      return re.sub("\.",'_', "%.2f" % num)
        
    def write_init_point(self, fp, point):

        fp.write("init-sample = %s\n" % point)

    def run(self, options):

        prefix = ""

        if options.model:
            prefix += "%s" % options.model
        if options.nb_samples:
            prefix += "_%dsamples" % options.nb_samples
        if options.delta:
            prefix += "_delta_%s" % self.ftoa(options.delta)      
        if options.lambda_temp:
            prefix += "_lambda_%s" % self.ftoa(options.lambda_temp)
        if options.init_points:
            init_points_file = open(options.init_points, "r")
            init_points = init_points_file.readlines()
            if options.num_init_point:
                prefix += "_start_%d" % options.num_init_point
            init_points_file.close()       
        if options.extend_mode:
            prefix += "_extend_%s" % options.extend_mode

        if options.suffix:
            fp = open("config_%s_%s.txt" % (prefix, options.suffix), "w")
        else:
            fp = open("config_%s.txt" % (prefix), "w")

        fp.write("output-prefix = %s\n" % prefix)

        if options.nb_samples:
            fp.write("nb-samples = %d\n" % options.nb_samples)
        if options.delta:
            fp.write("displace-delta = %.5f\n" % options.delta)
        if options.boltzk:
            fp.write("Boltzmann-constant = %.5f\n" % options.boltzk)
        if options.itemp:
            fp.write("temperature = %.5f\n" % options.itemp)
        if options.fails_temp:
            fp.write("temperature-max-reject = %d\n" % options.fails_temp)
        if options.lambda_temp:
            fp.write("lambda-T = %.5f\n" % options.lambda_temp)
        if options.fails_delta:
            fp.write("adaptative-displace-delta = %d\n" % options.fails_delta)
        if options.tau_delta:
            fp.write("lambda-D = %.5f\n" % options.tau_delta)
        if options.init_points:
            self.write_init_point(fp, options.init_points)
        if options.reinit:
            fp.write("reinit-number = %d\n" % options.reinit)
        if options.extend_mode:
            fp.write("moveset-mode = %s\n" % options.extend_mode)
        fp.close()

  ## parsing the command line
 #i################################################################################

parser = OptionParser()

parser.add_option("-m", "--model", dest="model", type=str, default="noname", help="Biological model name (ex: bln69)")
parser.add_option("-n", "--number-samples", dest="nb_samples", type=int, default=10000, help="Number of samples to generate")
parser.add_option("-d", "--delta", dest="delta", type=float, default=0.5, help="Step between two samples")
parser.add_option("-B", "--Boltzmann", dest="boltzk", type=float, default=1., help="Boltzmann constant")
parser.add_option("-t", "--temp-init", dest="itemp", type=float, default=1., help="Initial temperature")
parser.add_option("-f", "--fails-temp", dest="fails_temp", type=int, default=10, help="Number of fails before increasing the temperature")
parser.add_option("-l", "--lambda-temp", dest="lambda_temp", type=float, default=1.001, help="Multiplicative factor for increasing the temperature")
parser.add_option("--fails-delta", dest="fails_delta", type=int, help="Number of fails before increasing delta")
parser.add_option("--tau-delta", dest="tau_delta", type=float, help="Multiplicative factor for increasing delta")
parser.add_option("--points-file", dest="init_points", type=str, help="File listing initial dD-points")
parser.add_option("--num-point", dest="num_init_point", type=int, help="Index of the init point to take in the points file.")
parser.add_option("--suffix", dest="suffix", type=str, help="Suffix to add to the configuration file.")
parser.add_option("-e", "--extend-mode", dest="extend_mode", type=str, default="g", help="Extend mode: atomic, global or interpolation.")
parser.add_option("-r", "--reinit", dest="reinit", type=int, default="0", help="Number of steps before reinit (0 for no reinit).")



## Main
#i################################################################################
(options, args) = parser.parse_args()

Landscape_explorer_configuration_file_builder().run(options)
