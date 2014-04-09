#! /usr/bin/python

import re  #regular expressions 
import sys #misc system
import os
from optparse import OptionParser
import subprocess
import pdb

from BP_stats_res_level import BPs_stats_res_level
from BP_stats_res_level import BP_stats_res_level

# Connexion python - R:
# http://rpy.sourceforge.net/rpy2/doc-2.2/html/introduction.html
# http://rpy.sourceforge.net/rpy2/doc-2.2/html/introduction.html#calling-r-functions

# R manual
# http://stat.ethz.ch/R-manual/R-devel/library/stats/html/wilcox.test.html

import rpy2.robjects as Ro

## Accessing environment variable
#i################################################################################
def getenv_or_die(name):
    if not(name in os.environ.keys()):
        sys.exit(("The env. %s must be defined. exiting." % name))
    else:
        return os.environ.get(name)    


        
#i################################################################################
class Engine:

    def __init__(self, options):
        self.prog_options = options
        self.res_dir = ""
        
        #pdb.set_trace()
        self.homedir = getenv_or_die("HOME")
        self.user = getenv_or_die("USER")
        
        self.fname = "" # currently processed
        if self.prog_options.res_dir == "": 
            self.res_dir = "."
        else: 
            self.res_dir =  self.prog_options.res_dir
            
        #main DS for the output    
        self.patches = BPs_stats_res_level()
        
    def process_stat_files_dir(self):
        find_cmd = "find %s -iname \"*.stat\" " % self.res_dir
        for file in os.popen(find_cmd).readlines():     # run find command
            num  = 1
            cand = file[:-1]                       # strip '\n'
            self.parse_stat_file(cand)

    def process_stat_files_list(self):
        ifp = open(self.prog_options.lfiles)
        while 1:
            line = ifp.readline()
            if not line: break
            num  = 1
            cand = line[:-1]                       # strip '\n'
            print cand
            self.parse_stat_file(cand)


    #i################################################################################
    def parse_res_level_block(self, patch, fp):
        
        while 1:
            line=fp.readline()
            if not line: break
            
            # record whatever is interesting
            patch.process_line(line)
            # exit
            if re.search("--iresidue-count", line):
                break
            

    #i################################################################################
    def parse_stat_file(self,fname):

        words = os.path.split(fname)
        self.fname = words[1]

        print fname
        fp = open(fname)
        while 1:
            line=fp.readline()
            if not line: break

            if re.search("Exposed atoms, Atomic level", line):
                print "done"
                
            # statistics at the residue level    
            if re.search("Exposed atoms, Residue level", line):
                patch = BP_stats_res_level(self.fname)
                self.parse_res_level_block(patch, fp)

            if re.search("Face Connected Components level", line):
                print "done"
            if re.search("Circle-arc level", line):
                print "done"
        fp.close()
        self.patches.record_patch(patch)
        #self.stats_atom_level.compute_summary_statistics()
        
    def run(self):
        
        if self.prog_options.fname:
            self.parse_stat_file(self.prog_options.fname)
        if self.prog_options.lfiles:
            self.process_stat_files_list()
        else:
            self.process_stat_files_dir()

        # self.patches.dump()    
        r_resH = Ro.FloatVector( self.patches.get_perc_HL_H() )
        r_resL = Ro.FloatVector( self.patches.get_perc_HL_L() )
        
        # a test
        R = Ro.r
        tt = R["wilcox.test"](r_resH, r_resL)
        
        # http://dmine.blogspot.com/2008/05/save-r-plot-in-eps-format.html
        # http://rpy.sourceforge.net/rpy2/doc-2.2/html/introduction.html#calling-r-functions
        #R.X11()
        # r_ps = R["postscript"]
        # r_ps(file="testplot.eps")#, paper="special", width=10, height=10)#,  horizontal=FALSE)
        
        # plot the 2 histograms
        R["postscript"](file="histo_resL.eps")
        R["hist"](r_resL, xlab="xx", ylab="Freq.", col="red")

        R["postscript"](file="histo_resH.eps")
        R["hist"](r_resH, xlab="xx", ylab="Freq.", col="red")

        # plot the estimated densities
        # http://www.statmethods.net/graphs/density.html
        
        # to combine: 
        # http://tolstoy.newcastle.edu.au/R/help/06/08/33541.html
        # http://stackoverflow.com/questions/1366853/howto-superimpose-multiple-density-curves-into-one-plot-in-r
        L_dens = R["density"](r_resL)#, xlab="xx", ylab="Freq.", col="red")
        H_dens = R["density"](r_resH)#, xlab="xx", ylab="Freq.", col="red")
        R["postscript"](file="HL_dens.eps")
        R["plot"](L_dens,H_dens)
        

        # import rpy2.robjects as Ro
        # dat = Ro.r["mtcars"]
        # func = Ro.r("wilcox.test")
        #t = func(Ro.IntVector(aa), Ro.IntVector(bb))
        # interface to R

# parsing the command line
#i################################################################################
parser = OptionParser()

# leaving with the laptop: uploading
parser.add_option("-f", "--file", dest="fname", help="Input file", metavar="FILE")
parser.add_option("-l", "--lfiles", dest="lfiles", help="List of input files", metavar="FILE")
parser.add_option("-d", "--dir", dest="res_dir", type="string", default="", help="Dir. containing the results")
#parser.add_option("-c", action="store_true", dest="check", default=False, help="Check the command, but do not execute")

## Main
# run as / call as:
# ./do_stats.py -l lfiles.txt
# ./do_stats.py -f toto.stat
# ./bp_stats.py -d .

#i################################################################################
(options, args) = parser.parse_args()
eng = Engine(options)
eng.run()

