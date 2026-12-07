#! /usr/bin/python

import numpy as np
import re
import argparse
import pdb

from SBL import Random_generators_mixtures
from Random_generators_mixtures import *

# Main
# i ##############################################################################
class Data_generator(object):

    # choose the solver to be used throughout the simulation
    def __init__(self, options):
        self.options = options

    def run(self):
        ofname = None
        # gen a mixture from file spec
        if  self.options.specfile:
            rg = Randgen_mixture(self.options.specfile, self.options.ofname)
            data = rg.get_data()
            ofname = rg.save_data()

        # generate uniformly in a D dimension box
        elif self.options.model == "boxd":
            rg = Randgen_mixture_of_uniform_in_box_d(np.array([[0,0,0], [10,0,0],[20,0,0]]),
                             np.array([[1,0,0],[1,0,0], [1,0,0]]),
                             np.array([50,50,50]))
            data = rg.get_data()
            ofname = rg.save_data()

        # generate a cross in dim D
        elif self.options.model == "crossd":
            num=100; diam = 1
            rg = Randgen_cross_d(np.array([[0,0,0]]), num, diam, self.options.noise)
            data = rg.get_data()
            ofname = rg.save_data()
        # gen a generic gaussian in dim D
        elif self.options.model == "ggend":
            rg = Randgen_gaussian_generic_d(np.array(np.array([[0,0,0]])), 1000)
            data = rg.get_data()
            ofname = rg.save_data()
       # gen a generic gaussian in dim D
        elif self.options.model == "sslice":
            rg = Randgen_stairway_slices( np.array([[0,0,0], [0,0,1]]), 20, diam=1, deltaX=1, deltaH=1, noise=self.options.noise, n0=20)
            data = rg.get_data()
            ofname = rg.save_data()

        print("Generated ", ofname)
        if ofname is not None and self.options.viewer != None:
            if self.options.viewer == 'm':
                viewer = "meshlab"
            elif self.options.viewer == 'c':
                viewer = "CGALlab"

            cmd = "%s %s" % (viewer, ofname)
            os.system(cmd)


# options for using from the command line
################################################################################
parser = argparse.ArgumentParser(description='My parser')
# input filename ifname
parser.add_argument("-s", "--spec", dest="specfile", help="Mixture spec file--see doc")
parser.add_argument("-m", "--model", dest="model", help="Model name--basic testing")
parser.add_argument("-o", "--ofname", dest="ofname", default=None, help="ofname")
parser.add_argument("-n", "--noise", dest="noise", type=float, default=0, help="Noise level")

parser.add_argument("-v", "--view", dest="viewer", default=None, help="View: m:MeshLab c:CGALlab")


options = parser.parse_args()
proj   = Data_generator(options)
proj.run()
