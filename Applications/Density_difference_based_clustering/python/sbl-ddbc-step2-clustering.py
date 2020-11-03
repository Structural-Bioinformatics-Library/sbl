#!/usr/bin/python
# -*- coding: utf-8 -*-
"""
Copyright (c) 2008-2014 Inria Sophia Antipolis - Méditerranée (France).
All rights reserved.

This file is part of the STRUCTURAL BIOINFORMATICS LIBRARY (SBL, see http://sbl.inria.fr).
Inria freely grants, for the duration of the copyright, the worldwide non-exclusive right
to use this file for non-commercial research purposes only.
This file remains at your institution and is not published, distributed,
or otherwise transferred or made available to other than institution employees
and students involved in research under your supervision.

NO COMMERCIAL USE, EXPLOITATION NOR DISTRIBUTION IS AUTHORIZED BY THIS LICENSE.
PLEASE CONTACT Inria IF SUCH USE IS DESIRED (sbl-contact@inria.fr).

This file is provided "as is" and user undertakes to use the file on its own and entire liability.
Any express or implied warranties, including, but not limited to, the implied warranties of merchantability
and fitness for a particular purpose are disclaimed.

You should have received a copy of the license along with SBL (see LICENSE.txt).
If not, see <http://sbl.inria.fr/license>

Author(s)     : Alix Lhéritier <alix.lheritier@inria.fr>

"""

__author__ = 'alheriti'

##\sbl_add_program_to_Applications{sbl-ddbc-step-2-clustering.py, Density difference based clustering\, step 2: watershed transform based clustering, Density_difference_based_clustering}

import os
import argparse


class DDBC_step2:

    def __init__(self, options):
        self.options = options

        valid_options, error_message = self.check_options(options)
        if not valid_options:
            exit(error_message)

        os.system(get_command_line(options))


    def check_options(options):

        if (not options.points_filename or not options.weights_filename) and not options.nng_filename:
            return (False, "You should provide a file with the points and a file with the weights, or a XML file with the NNG.")

        if options.points_filename and options.weights_filename and options.nng_filename:
            return (False, "You should provide either a file with the points and a file with the weights, either a XML file with the NNG.")

        if not options.nng_filename and not options.num_neighbors:
            return (False, "You should provide a number of neighbors for computing the NNG.")

        if options.num_neighbors and int(options.num_neighbors) <= 0:
            return (False, "Number of neighbors should be strictely positive.")

        if options.nng_filename and options.perturb_weights:
            return (False, "Cannot perturb weights when the NNG is loaded from a file.")

        if options.persistence and float(options.persistence) < 0:
            return (False, "rho cannot be negative.")

        if options.sublevelset and float(options.sublevelset) < 0:
            return (False, "delta max cannot be negative.")

        return (True, "No error message")

    def get_command_line(options):
        cmd = options.executable_path

        if options.points_filename and options.weights_filename:
            cmd += " --points-file %s --heights-file %s" % (options.points_filename, options.weights_filename)
        else:
            cmd += " --nng-file %s" % options.nng_filename

        if options.perturb_weights:
            cmd += " --perturb-heights"

        if options.num_neighbors:
            cmd += " --num-neighbors %s" % options.num_neighbors

        if options.persistence:
            cmd += " --persistence-threshold %s" % options.persistence

        if options.sublevelset:
            cmd += " --sublevelset-threshold -%s" % options.sublevelset

        if options.output_directory:
            cmd += " -d %s" % options.output_directory

        if options.output_prefix:
            cmd += " -o %s" % options.output_prefix

        if options.verbose:
            cmd += " -v"

        return cmd



#i################################################################################
parser = argparse.ArgumentParser(description='My parser')
parser.add_argument('-e', '--executable-path', dest='executable_path', help='Path to the executable from the SBL performing the watershed transform (default is Morse analyzer with Euclidean distance)', default="sbl-Morse-theory-based-analyzer-nng-euclid.exe")
parser.add_argument('-p', '--points', dest='points_filename', help='Height function: samples i.e. observations, in point d format (.pointd  file format, see step 1)', default=None)
parser.add_argument('-w', '--weights', dest='weights_filename', help='Height function: elevation i.e. discrepancy computed at step 1 (.heightDiv file format, see step 1)', default=None)
parser.add_argument('-P', '--Perturb-weights', dest='perturb_weights', action = "store_true", help='Order preserving perturbation of heights to break ties between neighboring samples')

parser.add_argument('-N', '--NNG', dest='nng_filename', help='Optional XML file representing the nearest neighbors graph used by the watershed transform', default=None)
parser.add_argument('-n', '--num-neighbors', dest='num_neighbors', help='Number of neighbors used to build the Nearest Neighbors Graph', default=None)

parser.add_argument('-o', '--output-prefix', dest='output_prefix', help='Prefix for output files', default=None)
parser.add_argument('-d', '--directory', dest='output_directory', help='Directory for output files (default is working directory)', default=None)

parser.add_argument('-v', '--verbose', dest='verbose', action="store_true", help='Verbose mode')
parser.add_argument('--rho', dest='persistence', help='Persistence threshold rho (default: no persistence)', default=None)
parser.add_argument('--deltamax', dest='sublevelset', help='Sublevelset threshold deltaMax (default: no sublevelset)', default=None)

options = parser.parse_args()
step2 =  DDBC_step2(options)
