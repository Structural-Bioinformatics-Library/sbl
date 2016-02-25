#!/usr/bin/python

#  This script is a skeleton to call an executable on a set of files listes into a master file.
# Copy it in your working directory; to see how it works, execute the following:



import re  #regular expressions 
import sys #misc system
import os
from optparse import OptionParser
import pdb
#import rpy2.robjects as robjects
## Accessing environment variable
#i################################################################################

def getenv_or_die(name):
    if not(name in os.environ.keys()):
        sys.exit(("The env. %s must be defined. exiting." % name))
    else:
        return os.environ.get(name)    

def check_ifile(fname):
 if not os.path.isfile(fname):          
     sys.exit( ("problem with filename %s" % fname) )
     
#i################################################################################
class Engine:

    def __init__(self, options):
        self.prog_options = options

    # the     
    #plot_histogram()
    # todo: simpler way to plot
    #i################################################################################
    def plot_distance_histograms(self, res_dir):

        #plot histogram of all result files .ndist        
        dirList=os.listdir(res_dir)
        for result_file in dirList:
            rem_res_file_dist = re.search(r'(.+\.ndists)', result_file)
            if rem_res_file_dist:
                res_file = open("%s/%s" % (res_dir, rem_res_file_dist.group(1)))
                min_dist = 0.;
                max_dist = 0.;
                for line in res_file:
                    if min_dist == 0 or min_dist > float(line):
                        min_dist = float(line)
                    if max_dist == 0 or max_dist < float(line):
                        max_dist = float(line)
                res_file.close()
                cmd = "\n gnuplot -p -e \"filename=\'%s/%s\'; min=%.2f; max=%.2f\" %s/ABS-applications/Tomato/src/plot-histogram.gnuplot > %s/%s.eps" % (res_dir, rem_res_file_dist.group(1), min_dist, max_dist, getenv_or_die("ABSSSA_DIR"), res_dir , rem_res_file_dist.group(1))
                print cmd
                os.system(cmd)

    def eps_to_pdf_plots(self, res_dir):
    #i################################################################################
        os.chdir(res_dir)
        dirList=os.listdir(res_dir)
        dirList=os.listdir(".")
        for result_file in dirList:
            rem_res_file_dist = re.search(r'(.+\.eps)', result_file)
            if rem_res_file_dist:
                cmd = "ps2pdf -dEPSCrop %s" % (result_file)
                #sys.exit(cmd)
                os.system(cmd)
                
    # exploring BLN models
    #i################################################################################
    def explore_bln_models(self):

        bln_sizes = [10]     # num of residues
        nb_frames = [100]    # ,1000
        nb_neighbors = [10]

        data_dir = "%s/landscapes/bln/version2/data" % getenv_or_die("MOLS_ARCHIVES_WC")
        res_dir  = "%s/landscapes/bln/version2/results" % getenv_or_die("MOLS_ARCHIVES_WC")

        data_dir = "/home/fcazals/practical/data-bln"
        red_dir =  "/home/fcazals/practical/data-bln"
        for k in nb_neighbors:
            for f in nb_frames:
                for s in bln_sizes:
                    
                    ifname_s1 =    "%s/bln_%s_%s_s1.dat" % (data_dir,s,f); check_ifile(ifname_s1)
                    ifname_m1 =    "%s/bln_%s_%s_m1.dat" % (data_dir,s,f); check_ifile(ifname_m1)
                    ifname_m2 =    "%s/bln_%s_%s_m2.dat" % (data_dir,s,f); check_ifile(ifname_m1)
                    ifname_trans = "%s/bln_%s_%s_t.dat"  % (data_dir,s,f); check_ifile(ifname_trans)
                    print "Filenames: %s / %s / %s / %s\n" % (ifname_s1, ifname_m1, ifname_m2,ifname_trans)

                    suffix_cmds = "-d %s -o toto" % res_dir
                    
                    cmd_one = "./tomato-BLN-k.exe -s %s  -m %s -k %s %s"          % (ifname_s1,ifname_m1,k,suffix_cmds)
                    cmd_two = "./tomato-BLN-k.exe -s %s  -m %s -t %s -k %s %s"    % (ifname_s1,ifname_m2,ifname_trans,k,suffix_cmds)
                    if self.prog_options.check:
                        print cmd_one
                        print cmd_two

                    if self.prog_options.mode == "run":
                        os.system(cmd_one)
                        os.system(cmd_two)
                        
        # plot the histograms of distances
        # pdb.set_trace()
        if self.prog_options.mode == "plot":
            self.plot_distance_histograms(res_dir)
        # convert to pdf files    
        if self.prog_options.mode == "pdf":
            self.eps_to_pdf_plots(res_dir)
        
    def explore_synthetic_models(self):
    #i################################################################################

        data_dir = "%s/landscapes/synthetic/himmelblau/grid/data"    % getenv_or_die("MOLS_ARCHIVES_WC")
        res_dir  = "%s/landscapes/synthetic/himmelblau/grid/results"  % getenv_or_die("MOLS_ARCHIVES_WC")
        
        models = ["himmelblau_a_2dim_grid_900samples.enl","himmelblau_a_2dim_grid_10000samples.enl"]
        models = []
        for k in nb_neighbors:
            for m in models:

                ifname = "%s/%s" % (data_dir,m); check_ifile(ifname)
                suffix_cmds = "-d %s -o" % res_dir
                cmd = "./tomato-grid-dD.exe -f %s  %s" % (m,suffix_cmds)
                #print cmd
                if self.prog_options.mode == "run":
                    os.system(cmd)
                    
        # plot the histograms of distances
        if self.prog_options.mode == "plot":
            self.plot_distance_histograms(res_dir)
        # convert to pdf files    
        if self.prog_options.mode == "pdf":
            self.eps_to_pdf_plots(res_dir)
    # process a list of input files
    def run(self):
        if self.prog_options.data == "bln":
            self.explore_bln_models()
        elif self.prog_options.data == "syn":
            self.explore_synthetic_models()


## parsing the command line
#i################################################################################
parser = OptionParser()

parser.add_option("-f", "--ifile", dest="ifile", help="input FILE", metavar="FILE")
parser.add_option("-d", "--data", dest="data", help="Data: bln (bln) or synthetic (syn)?")
parser.add_option("-m", "--mode", dest="mode", help="Run mode: run plot pdf")
parser.add_option("-c", "--check", dest="check", default=False, action="store_true", help="Check, do not execute")

## Main
#i################################################################################
(options, args) = parser.parse_args()
eng = Engine(options)
eng.run()


