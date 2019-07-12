#! /usr/bin/python

# Copyright (c) 2008-2014 Inria Sophia Antipolis - Mediterranee (France).
# All rights reserved.
#
# This file is part of the STRUCTURAL BIOINFORMATICS LIBRARY (SBL, see http://sbl.inria.fr).
# Inria freely grants, for the duration of the copyright, the worldwide non-exclusive right
# to use this file for non-commercial research purposes only.
# This file remains at your institution and is not published, distributed,
# or otherwise transferred or made available to other than institution employees
# and students involved in research under your supervision.
#
# NO COMMERCIAL USE, EXPLOITATION NOR DISTRIBUTION IS AUTHORIZED BY THIS LICENSE.
# PLEASE CONTACT Inria IF SUCH USE IS DESIRED (sbl-contact@inria.fr).
#
# This file is provided "as is" and user undertakes to use the file on its own and entire liability.
# Any express or implied warranties, including, but not limited to, the implied warranties of merchantability
# and fitness for a particular purpose are disclaimed.
#
# You should have received a copy of the license along with SBL (see LICENSE.txt).
# If not, see <http://sbl.inria.fr/license>
#
# Author(s)     : Frederic Cazals
#                 Romain Tetley
# Contact       : sbl-contact@inria.fr


# Generating results in current dir
# ./sbl-structural-motifs-computer.py -i ../../demos/fatcat-2003-pdb-files -f ../../demos/fatcat-2003-pdb-files/list-pairs-of-structures--fatcat-2003.txt -a three
# ./sbl-structural-motifs-computer.py -i ../../demos/fatcat-2003-pdb-files -f ../../demos/fatcat-2003-pdb-files/misc.txt -a three

# Generating results elsewhere
# ./sbl-structural-motifs-computer.py -i ../../demos/fatcat-2003-pdb-files -f ../../demos/fatcat-2003-pdb-files/list-pairs-of-structures--fatcat-2003.txt -a three -o ~/sbl-prod/sm/results-fatcat
# ./sbl-structural-motifs-computer.py -i ../../demos/fatcat-2003-pdb-files -f ../../demos/fatcat-2003-pdb-files/misc.txt -a three -o ~/sbl-prod/sm/results


import pdb
import re  #regular expressions
import sys #misc system
import os
from optparse import OptionParser
import subprocess

from SBL import PALSE
from PALSE import *

from SBL import Structural_motifs
from Structural_motifs import *

from optparse import OptionParser
import scipy.stats as stat
from scipy import ndimage
import numpy as np
from scipy import spatial as sp
from scipy.cluster import hierarchy as hc
import matplotlib.pyplot as plt

## Accessing environment variable
#i################################################################################
def getenv_or_die(name):
    if not(name in os.environ.keys()):
        sys.exit(("The env. %s must be defined. exiting." % name))
    else:
        return os.environ.get(name)



# Project
#i################################################################################
class Structural_motifs_computer:

    def __init__(self, options):
        self.options = options
        self.tuples = []

        self.pdbid1 = ""
        self.pdbid2 = ""
        self.pdbid12 = ""

        self.scatter_plots = {}
        self.hasse_diagrams = {}

        # make sure output directory for plots exists
        if not os.path.exists(self.options.odir_main):
             os.system( ("mkdir -p %s" % self.options.odir_main) )

        self.odir_plots = "%s/plots"  % self.options.odir_main
        if not os.path.exists(self.odir_plots):
            os.system( ("mkdir -p %s" % self.odir_plots) )

        # we may use one, two or three aligners
        self.aligners = []
        if self.options.aligner == "kpax"     :
            self.aligners.append("kpax")
        elif self.options.aligner == "apurva" :
            self.aligners.append("apurva")
        # kpax and apurva
        elif self.options.aligner == "two" :
            self.aligners.append("kpax")
            self.aligners.append("apurva")
        # kpax and apurva and fatact
        elif self.options.aligner == "three" :
            self.aligners.append("kpax")
            self.aligners.append("apurva")
            self.aligners.append("fatcat")

        else: sys.exit("Aligner not valid: kpax or apurva or two")

        self.filtration = "cd"
        self.lrmsd_ratio = 0.8
        self.min_motif_size = 10
        self.PD_dist_threshold = 0 # PD distance  threshold

    def load_tuples(self):
        if not self.options.ifname: sys.exit("File not provided: use option -f")
        lines  = open(self.options.ifname, "r").readlines()
        for line in lines:
            if re.search("^#", line): continue
            aux = re.split("\s+", line)
            self.tuples.append(aux)



    def process_two_structures(self, aligner, aligner_tag, t):
        # output directory
        ifname1 = t[0]; chain1 = t[1]; ifname2 = t[2]; chain2 = t[3]
        odir = "%s/%s/%s-%s--%s-%s" % (self.options.odir_main, aligner_tag, ifname1, chain1, ifname2, chain2)
        if os.path.exists(odir):
            os.system( ("rm %s" % odir) )
        os.system( ("mkdir -p %s" % odir) )

        # run command
        cmd = "%s  --motif-size %s --lrmsd-threshold %s" % (aligner, self.min_motif_size, self.lrmsd_ratio)

        # PDB loader: occupancy policy
        cmd += " --allow-incomplete-chains -p %s" % self.options.occupancy

        # chains
        cmd += " --pdb-file %s/%s --chains %s --pdb-file %s/%s --chains %s --directory-output %s  --module-uid --log" % \
        (self.options.idir, ifname1, chain1, self.options.idir, ifname2, chain2, odir)

        # nb: for CD: PD are identiical, so that we compare the same points of the PD -> dist-threshold = 0
        if self.filtration == "sfd":
            cmd += " --use-sfd-filtration"

        if self.options.show_diagrams:
            cmd += " --show-diagrams"

        print(cmd)
        if self.options.dry:
            sys.exit()
        if self.options.verbose:
            print("Executing ",cmd)
        os.system(cmd)

        # list output files
        cmd = "ls %s" % odir
        ofnames = os.popen(cmd).readlines()
        log_fn = sblpyt.find_file_in_output_directory("log.txt",  odir)
        print("Log file:", log_fn)

        # generate and store the pdf files for Hasse diagrams
        hasse1 = Structural_motifs_plotter.generate_hasse_pdf(self.pdbid12, odir, aligner_tag, "hasse_diagram_one.dot", "one", self.odir_plots)
        hasse2 = Structural_motifs_plotter.generate_hasse_pdf(self.pdbid12, odir, aligner_tag, "hasse_diagram_two.dot", "two", self.odir_plots)

        if not self.hasse_diagrams.has_key(self.pdbid12):
            self.hasse_diagrams[self.pdbid12] = [hasse1, hasse2]
        else:
            self.hasse_diagrams[self.pdbid12].append(hasse1)
            self.hasse_diagrams[self.pdbid12].append(hasse2)

        return odir



    # process four - tuple t
    def process_pair_from_4tuple(self, t):

            self.pdbid1 = re.sub(".pdb", "", t[0])
            self.pdbid2 = re.sub(".pdb", "", t[2])
            self.pdbid12 = "%s-%s" % (self.pdbid1, self.pdbid2)

            scatter_plot_title = "%s-%s" % (self.pdbid1, self.pdbid2)
            ofn_scatter_plot = "%s/%s-%s-p%s.pdf" % (self.odir_plots, self.pdbid1, self.pdbid2, self.options.occupancy)

            motifs_collector = Motifs_calculation_collector(ofn_scatter_plot)
            for aligner in self.aligners:
                if aligner == "kpax":
                    odir = self.process_two_structures("sbl-structural-motifs-chains-kpax.exe", "kpax", t)
                    motifs_collector.process_alignment(odir)
                elif aligner == "apurva":
                    odir = self.process_two_structures("sbl-structural-motifs-chains-apurva.exe", "apurva", t)
                    motifs_collector.process_alignment(odir)
                elif aligner == "fatcat":
                    motifs_collector.process_fatcat_entry(t[0])

            # all aligners used: prepare aggregate figure
            Structural_motifs_plotter.plot(motifs_collector, scatter_plot_title,  ofn_scatter_plot, self.options.show_diagrams)
            self.scatter_plots[self.pdbid12] = ofn_scatter_plot

    def latex(self):

        tex = "\\documentclass{article}\n\\usepackage{graphicx}\n\\usepackage{float}\n\\usepackage[usenames,dvipsnames]{xcolor}\n\\usepackage{fullpage}\n"
        tex += "\\title{}\n\\author{ABS}\n"
        tex += "\\begin{document}\n"

        # process all cases
        for k in self.scatter_plots.iterkeys():

            tex += "\\clearpage\n\\centerline{\includegraphics[width=10cm]{%s}}\n\n" % os.path.split(self.scatter_plots[k])[1]
            hds = self.hasse_diagrams[k]


            tex += "\\begin{center}\n"
            tex += "\\begin{tabular}{cc}\n"

            if len(hds) >= 2:
                pdf1 = os.path.split(hds[0])[1]; pdf2 = os.path.split(hds[1])[1]
                tex += "\includegraphics[width=7cm]{%s} &  \includegraphics[width=7cm]{%s}\\\\\n"  % (pdf1, pdf2)
                tex += "%s & %s\\\\\n" % (pdf1, pdf2)

            if len(hds) >= 4:
                pdf1 = os.path.split(hds[2])[1]; pdf2 = os.path.split(hds[3])[1]
                tex += "\includegraphics[width=7cm]{%s} &  \includegraphics[width=7cm]{%s}\\\\\n"  % (pdf1, pdf2)
                tex += "%s & %s\\\\\n" % (pdf1, pdf2)

            tex += "\end{tabular}\n"
            tex += "\\end{center}\n\n"

        tex += "\\end{document}\n"
        fp = open( ("%s/report.tex" % self.odir_plots), "w")
        fp.write(tex)
        fp.close()

    def run(self):
        # list of cases to process: one case <=> one comparison
        self.load_tuples()


        # process all cases
        for i in range(0, len(self.tuples)):
            self.process_pair_from_4tuple( self.tuples[i] )

        # cleanup
        os.system("rm tmp__persistence_diagram.txt tmp__persistence_diagram.plot tmp__persistence_diagram.pdf tmp__disconnectivity_forest.eps tmp__disconnectivity_forest.pdf score_points.txt iterative_alignment_statistics.txt")

        # check
        print(self.scatter_plots)
        print(self.hasse_diagrams)
        self.latex()

#options
#i################################################################################
parser = OptionParser()
parser.add_option("-i", "--input-pdb-dir", dest="idir",  default="pdb", help="Directory containing the PDB files. Default is pdb")
parser.add_option("-f", "--file", dest="ifname", metavar="FILE", help="Input file name, one 4-tuple per line ie (pdbid, chain, pdbid, chain)")
parser.add_option("-d", action="store_true", dest="dry", default=False, help="Dry ie do not run")
parser.add_option("-v", "--verbose", action="store_true", dest="verbose", default=False, help="Verbose")

parser.add_option("-p", "--occupancy", dest="occupancy",  default="4", help="Occupancy policy for PDB loader -- 1 to 5 as usual")

parser.add_option("-a", "--aligner", dest="aligner",  default="kpax", help="Aligner: kpax, apurva, two (ie kpax+apurva), three (ie kpax+apurva+fatcat)")
parser.add_option("-m", "--min-motif-size", dest="min_motif_size",  default="10", help="Min motif size")
parser.add_option("-l", "--lrmsd-ratio", dest="lrmsd_ratio",  default="0.8", help="lRMSD ratio")
parser.add_option("-P", "--PD-dist-threshold", dest="ps_dist_threshold",  default="0.8", help="PD distance threshold")

parser.add_option("-s", "--show-diagrams", action="store_true", dest="show_diagrams", default=False, help="Display-show  the diagrams")
parser.add_option("-o", "--output-dir", dest="odir_main",  default="results", help="Output dir for results files and plots")

(options, args) = parser.parse_args()
proj = Structural_motifs_computer(options)
proj.run()
