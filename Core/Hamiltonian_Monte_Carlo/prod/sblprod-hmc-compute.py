#! /usr/bin/python

"""
This script serves two main goals: running the calculation of polytope volumes; doing the stats

0. Short recap of the three main commands
(from matlab dir) ../prod/sblprod-hmc-compute.py -m ../prod/specs/hmc-all.spec ../python/har-W500-4-2-all.spec -r -x shell -P 12 -d ~/hmc-prod-d5
(from matlab dir) nohup csh sblprod-hmc-compute.csh
(from prod dir) sblprod-hmc-compute.py -m specs/hmc-all.spec specs/har-W500-4-2.spec -s -d ~/hmc/hmc-prod-d5

1. GOAL 1: run calculations
In a first attempt, the script was launching the matlab calculations, handling the parallelism by checking the termination
of matlab processes -- see the class  Process_manager. this did not work though, due a some problem between python/matlab.

The final solution adopted consisted of dumping a shell script with NUM processes launched in parallel (option -P), and then a
wait command before launching the next round of NUM processes. Practically:

* Step 1: from the *matlab* directory of the package, generate the shell script:
../prod/sblprod-hmc-compute.py -m ../prod/specs/hmc-all.spec ../python/har-W500-4-2-all.spec -r -x shell -P 12 -d ~/hmc-prod-d5

Options used in this example: -m to specify the 'modes' ie experiments; -r to run; -x : dump the schell script; -P: num of calculations in parallel; -d: output dir

* Step 2: execute the csh script generated:
nohup csh sblprod-hmc-compute.csh

Nb: all calculations were run on mouflage20.inria.fr

2. GOAL 2: perform the statistics ie prepare the latex tables and do the scatter plots with matplotlib.
From the prod directory:
./sblprod-hmc-compute.py -m specs/hmc-all.spec specs/har-W500-4-2.spec -s -d ~/hmc/hmc-prod-d5

Options used in this example: -s : stats; -d: input directory
"""

import math
import pdb
import re  #regular expressions
import sys #misc system
import os
import subprocess
import argparse
from itertools import product
import statistics as stats
import subprocess
import glob

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

"""
Architecture of the code
Experiment_spec:
Experiments_spec: bag of Experiment_spec, obtained from the product of lists

Experiment_one_run:
Stats_experiment_summary:
Stats_experiment_repeats: bag of Experiment_one_run, producung the Experiment_tex_summary

Project
* prepare the specs for one mode
* run the repeats
"""

#i################################################################################
## INPUT
#i################################################################################
#D_ofnames = set() # debug

# Created from entry of list
# cases = list(product(self.algs, self.polytopes,  self.dims, self.epsilon, self.rounding, self.W_abc))
#i################################################################################
class Experiment_spec:
    def __init__(self, atuple):
        self.options = options

        self.algo = atuple[0]
        self.polytope = atuple[1]
        self.dim = atuple[2]
        self.eps = atuple[3]
        self.rounding = atuple[4]

        W = atuple[5]
        self.W_a = W[0]; self.W_b = W[1]; self.W_c = W[2]
        self.num_rebounds = W[3]
        self.num_repeats = atuple[6]

        self.base_id = 0 # in case of renumbering

    @staticmethod
    def spec_from_dirname(dirname):
          # ALGhmc-POLYtriply-stochastic-D10-EPS0dot05-W-a30-W-b4-W-c1dot5
            val_re = re.compile("ALG(\w\w\w)-POLY([\w_-]+)-D(\d+)-EPS([\d\.]+)-ROUNDING\d+(.*)")
            rem = val_re.search(dirname)
            if rem:
                algo = rem.group(1).upper()
                tmp = re.findall(r"[\d\.]+", rem.group(5))

                if algo == "har" or algo == "HAR":
                    algo_params_str = "-Wa%s-Wb%s-Wc%s" % (int(float(tmp[0])), tmp[1], tmp[2])
                elif algo == "hmc" or algo == "HMC":
                    algo_params_str = "-Wa%s-Wb%s-Wc%s-r%s" % (int(float(tmp[0])), tmp[1], tmp[2], tmp[3])

                poly = rem.group(2); poly2 = re.sub("_", "-", re.sub("simplex", "$\\\\Delta$", poly))
                dim = int(rem.group(3))
                eps = float(rem.group(4))
                return (algo, algo_params_str, poly, dim, eps)
            else:
                sys.exit( ("could not decode "+dirname) )


    def get_exp_prefix(self):
        prefix = "ALG%s-POLY%s-D%s-EPS%s-ROUNDING%s-W_a%s-W_b%s-W_c%s-W_r%s" %\
            (self.algo, self.polytope, self.dim, self.eps, self.rounding, self.W_a, self.W_b, self.W_c, self.num_rebounds)
        return prefix

    def get_ofile(self):
        return self.get_exp_prefix() + ".txt"

    # renumber in odir, in case the ids would not be consecutive
    # renumber from 1 to n
    def renumber(self, odir):
        # files = os.listdir(odir);
        files = [fn for fn in os.listdir(odir) if fn.endswith('.txt')]
        n = len(files)

        cmd = "mkdir %s/tmp" % odir
        os.system(cmd)

        for i in range(0, n):
            n_suffix = "--repeat%s.txt" % (i+1)
            new_name = re.sub("--repeat\d+\.txt", n_suffix, files[i])
            cmd = "mv %s/%s %s/tmp/%s" % (odir,files[i], odir,new_name)
            os.system(cmd)


        cmd = "mv %s/tmp/* %s" % (odir, odir)
        os.system(cmd)
        cmd = "rmdir %s/tmp" % odir
        os.system(cmd)

    # count num of existinf files in the output directory

    def update_num_repeats(self):
        odir = "%s/%s" % (self.options.oprefix,self.get_exp_prefix())

        if os.path.exists(odir):
            #files = os.listdir(odir)
            files = [fn for fn in os.listdir(odir) if fn.endswith('.txt')]

            missing = self.num_repeats-len(files)
            if missing<0: missing = 0
            #print(len(files), missing)
            if len(files)>0:
                if missing>0:
                    msg = "(goal1:%s) to %s for %s" % (self.num_repeats, missing, self.get_exp_prefix())
                    print(msg)
                    self.renumber(odir)
                    self.base_id = len(files)            # new indices will start at base_id+1
        else:
            missing = self.num_repeats
            msg = "(goal2:%s) to %s for %s" % (self.num_repeats, missing, self.get_exp_prefix())
            print(msg)
        return missing

    def run_repeats(self):
        eps_str = re.sub("\.", "dot", str(self.eps))
        W_a_str = re.sub("\.", "dot", str(self.W_a))
        W_b_str = re.sub("\.", "dot", str(self.W_b))
        W_c_str = re.sub("\.", "dot", str(self.W_c))

        # count and possibly rename files
        new_num = self.update_num_repeats()

        # perform repeats
        matlab_run_options = []
        for r in range(1, new_num+1):
            # ofile from spec
            exp_prefix = self.get_exp_prefix()
            # add prefix and repeat number
            odir = "%s/%s" % (self.options.oprefix, exp_prefix)
            if self.options.exe_type != "dry" and not os.path.exists(odir):
                cmd = "mkdir -p %s" % odir
                os.system(cmd)
            ofname = "%s/%s--repeat%s.txt" % (odir, exp_prefix, r+self.base_id)

            # nb: individual command is
            # matlab -r "RunVolume(10,'birkhoff','hmc', 0.1,0, 50,4,1, 'stdtest')" -nodisplay
            matlab_r_option = "RunVolume(%s, '%s', '%s', %s, %s, %s, %s, %s, %s, '%s')" % \
                (self.dim, self.polytope, self.algo, self.eps, self.rounding, self.W_a, self.W_b, self.W_c, self.num_rebounds, ofname)
            # trick to test the hybrid algo
            #cmd = "matlab -r \"%s\" -nodisplay" % matlab_r_option
            matlab_run_options.append(matlab_r_option)

            # # debug toto
            # if not (ofname in D_ofnames):
            #     D_ofnames.add(ofname)
            # else:
            #     print("duplicated"); sys.exit()

        # return num repeats
        return matlab_run_options


# Collection of Experiments
#i################################################################################
class Experiments_spec:
    def __init__(self, options):
        self.options = options

        self.odir = ""
        self.dims_list = []
        self.algos_list = []
        self.polytopes_list = [] # ['cube', 'isotropic_simplex', 'standard_simplex', 'birkhoff', 'triply_stochastic']
        self.epsilon_list = [] # >0 <1
        self.rounding_list = [0]
        self.W_abcr_list = []
        self.num_repeats_list = [3]

        self.specs = []

    def compute_specs_from_file(self, specfile):
        self.specs = []
        self.load_specs(specfile)

        # override the value in the spec file
        if self.options.num_repeats:
            self.num_repeats_list = [self.options.num_repeats]
        # print("Num repeats"); sys.exit(self.num_repeats_list)

        self.specs = []
        cases = list(product(self.algos_list, self.polytopes_list,  self.dims_list, self.epsilon_list, self.rounding_list, self.W_abcr_list, self.num_repeats_list))
        for case in cases:
            exp = Experiment_spec(case)
            self.specs.append( exp )
        return self.specs

    # Formerly
    # def simul_hmc_abc1(self):
    #      self._simul_hmc_abc(50, 0, 0)
    #  def simul_hmc_abc2(self):
    #      self._simul_hmc_abc(50, 4, 0.5)
    #  def simul_hmc_abc3(self):
    #      self._simul_hmc_abc(50, 4, 1.5)
    def load_specs(self, specfile):
        lines = open(specfile).readlines()
        for line in lines:
            if re.search("^#", line):
                continue
            if re.search("dims", line.rstrip()):
                self.dims_list = [int(x) for x in re.findall(r"\d+", line.rstrip())]
                print(self.dims_list)
            elif re.search("polytopes", line.rstrip()):
                self.polytopes_list = [ re.findall(r"[\w\d_-]+", line.rstrip())[1:] ][0]
                print(self.polytopes_list)
            elif re.search("epsilon", line.rstrip()):
                self.epsilon_list = [float(x) for x in re.findall(r"\d*\.\d+", line.rstrip())]
                print(self.epsilon_list)
            elif re.search("algos", line.rstrip()):
                self.algos_list = [ re.findall(r"([\w\d_-]+)", line.rstrip())[1:] ][0]
                print(self.algos_list)
            # W is a 4-tuple =>  list of 4-tuples
            elif re.search("algo_params_abcr", line.rstrip()):
                tmp = [float(x) for x in re.findall(r"\d*\.?\d+", line.rstrip())]
                ntuples = len(tmp)//4
                for i in range(0,ntuples):
                    self.W_abcr_list.append( (tmp[4*i], tmp[4*i+1], tmp[4*i+2], tmp[4*i+3]) )
                print(self.W_abcr_list)

            elif re.search("num_repeats", line.rstrip()):
                self.num_repeats_list = [int(x) for x in re.findall(r"\d+", line.rstrip())]
                print(self.num_repeats_list)
        self.rounding_list = [0]



    def _simul_hmc_abcr(self, a, b, c, r):
        self.dims = [10, 50, 100]
        self.algos = ['hmc']
        self.polytopes = ['cube', 'isotropic_simplex', 'standard_simplex', 'birkhoff', 'triply_stochastic']
        self.epsilon = [0.01]
        self.rounding = [0]
        self.W_abcr = [(a,b,c, d)]
        self.options.num_repeats = 50


    def get_odir(self):
        return self.odir





#i################################################################################
# OUTPUT
#i################################################################################

# One_run_result:
# Experiment_tex_summary:
# Experiment: results for one experiment, summarized by one Experiment_tex_summary
#i################################################################################
class Experiment_one_run:
    #vol_estimate 7.9002833321e+02
    #vol_exact 1.0240000000e+03
    #num_steps 13516
    #num_hmc_steps 0
    #num_exit_with_doubles 0
    # num_hmc_rejected 0
    #time 0.988427
    def __init__(self, ofn):
        self.ofn = ofn
        self.res = {"vol_estimate": -1, "vol_exact": -1, "num_steps": -1, "num_hmc_steps": -1, "num_exit_with_doubles":  -1, "num_hmc_rejected": -1, "time": -1, "annealing_schedule": []}
        self.parse(ofn)
    def pretty_print(self):
        return str(self.res)

    def parse(self, ofn):
        lines = open(ofn).readlines()

        for line in lines:
            line = line.rstrip()
            aux = re.split("\s+", line)
            if len(aux) != 2:
                continue
            if not aux[0] in self.res.keys():
                print(aux[0])
                sys.exit("Key unknown in result")

            if aux[0] == "annealing_schedule":
                self.res[aux[0]].append( float(aux[1] ) )
            else:
                self.res[aux[0]] = float(aux[1])

        # check: all values (but vol_exact) must be != -1
        pb = False
        for (key,val) in self.res.items():
            if key != "vol_exact" and val == -1:
                pb = True
                msg = "Result file not complete: " + self.ofn + " ; values:" + str(self.res)
                print("WARNING-ERROR", msg)
                #sys.exit()


# To collect all repeats for a given experiment
class Stats_experiment_summary:
    def __init__(self, sorting_key, model, dim, algo):
        self.sorting_key = sorting_key
        self.model = model
        self.dim = dim
        self.algo = algo

        self.tex_str_model = ""
        self.tex_str_volume = ""
        self.tex_str_misc = ""

        self.stats = {"error_med"  : -1, "error_stdev": -1, "time_med" : -1, "time_stdev": -1}

    def get_stat(self, stat_label):
        return self.stats[stat_label]

    def set_tex_strings(self, tex_str_model, tex_str_volume, tex_str_misc):
        self.tex_str_model = tex_str_model
        self.tex_str_volume = tex_str_volume
        self.tex_str_misc = tex_str_misc

    def set_stats(self, vol_estimates_error_med, vol_estimates_error_stdev, time_med, time_stdev):
        self.stats["error_med"]   = vol_estimates_error_med
        self.stats["error_stdev"] = vol_estimates_error_stdev
        self.stats["time_med"]    = time_med
        self.stats["time_stdev"]  = time_stdev


# Fixed: poly, dimension, eps, W
class Stats_experiment_repeats:
    def __init__(self, mode, exp_dir):
        #self.mode = mode # replaces by algo+algo_params_str
        self.exp_dir = exp_dir
        self.exp_name = os.path.basename(exp_dir)
        (algo, algo_params_str, poly, dim, eps) = Experiment_spec.spec_from_dirname(self.exp_name)
        self.sorting_key = "%s-d%s" % (poly, dim)

        self.runs = [] # list of Experiment_one_run

        if os.path.exists(exp_dir):
            files = [fn for fn in os.listdir(exp_dir) if fn.endswith('.txt')]
            for res_file in files:
                dfn = "%s/%s" % (exp_dir, res_file)
                one_run = Experiment_one_run(dfn)
                self.runs.append(one_run)

        print("Num repeats for ", self.exp_name," is ",len(self.runs))

    def plot_annealing_schedule_for_repeats(self):
        print(self.exp_name)
        ofname = "/home/fcazals/ann-sched--" + re.sub("\.", "dot", self.exp_name) + ".png"
        for i in range(0, len(self.runs)):
            run = self.runs[i]
            ann_sch = run.res["annealing_schedule"]
            ann_schi = list(range(1, 1+len(ann_sch)))
            name = "repeat %s" % i
            plt.plot(ann_schi, ann_sch, label=name)
        plt.savefig(ofname)
        plt.clf()

    def format_repeats_values(self, values, aformat, endline=False):
        print(values)
        try:
            median = stats.median_high(values) # stats.median() .median_low() .median_high()
            stdev =  stats.stdev(values)
        except OverflowError:
            median = -1
            stdev = -1

        if aformat=="int":
            tex_str = " %d & " % median; tex_str += " {0:.3E}".format(stdev)
        elif aformat == "sci_not":
            tex_str  = " {0:.3E}".format(median)  + " & " + " {0:.3E}".format(stdev)
        else:
            sys.exit("Format unknown")

        if endline:
             tex_str += " \\\\"
        else:
            tex_str += " & "
        return tex_str

    # tex_str_poly
    # tex_str_vol
    # tex_str_misc
    def summarize_experiment(self):
        # todo try catch
        if len(self.runs)<3:
            return "cannot"

        # Section: model
        #ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
        # extract values
        (algo, algo_params_str, poly, dim, eps) = Experiment_spec.spec_from_dirname(self.exp_name)

        #algo = self.mode.upper()
        algo = algo + algo_params_str

        tex_str_poly = "%s & %s & %s & %s & %s &" % (len(self.runs), algo, poly, dim, eps)
        tex_str_poly = re.sub("simplex", "$\\\\Delta$",  tex_str_poly) # toto
        tex_str_poly = re.sub("_", "-", tex_str_poly)

        # Section: volume estimates
        #ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
        tex_str_vol = ""
        vol_exacts = [r.res["vol_exact"] for r in self.runs]
        vol_exact = stats.median(vol_exacts)
        if vol_exact == -1:
            tex_str_vol = " NA & "
        else:
            tex_str_vol += "{0:.3E}".format( vol_exact )  + " & "

        vol_estimates = [r.res["vol_estimate"] for r in self.runs]

        # ratio or error
        #vol_estimates_errors = [r.res["vol_estimate"]/vol_exact for r in self.runs] # ratio
        if vol_exact != 0.0:
            vol_estimates_errors = [abs(r.res["vol_estimate"]-vol_exact)/vol_exact for r in self.runs]  # error
        else:
            vol_estimates_errors = [-1  for r in self.runs]  # error
        vol_estimates_errors_med   = stats.median(vol_estimates_errors)
        vol_estimates_errors_stdev = stats.stdev(vol_estimates_errors)

        s_vole_min = min(vol_estimates); tex_str_vol += " {0:.3E}".format(s_vole_min)  + " & "
        s_vole_max = max(vol_estimates); tex_str_vol += " {0:.3E}".format(s_vole_max) + " & "

        tex_str_vol  += self.format_repeats_values(vol_estimates, "sci_not", endline=False)
        if vol_exact == -1:
            tex_str_vol += " NA & NA \\\\"
        else:
            tex_str_vol += self.format_repeats_values(vol_estimates_errors, "sci_not", endline=True)

        # Section: other stats
        #ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
        num_steps = [r.res["num_steps"] for r in self.runs]
        tex_str_misc = self.format_repeats_values(num_steps, "sci_not", endline=False)

        if re.search("HMC", algo):
            num_hmc_steps = [r.res["num_hmc_steps"] for r in self.runs]
            tex_str_misc += self.format_repeats_values(num_hmc_steps, "sci_not", endline=False)

            num_exits = [r.res["num_exit_with_doubles"] for r in self.runs]
            tex_str_misc += self.format_repeats_values(num_exits, "int", endline=False)

            num_rejected = [r.res["num_hmc_rejected"] for r in self.runs]
            tex_str_misc += self.format_repeats_values(num_rejected, "int", endline=False)
        else:
            tex_str_misc += " NA & NA & NA & NA & NA & NA &"

        times = [r.res["time"] for r in self.runs]
        times_med = stats.median(times); times_stdev = stats.stdev(times)

        tex_str_misc += self.format_repeats_values(times, "sci_not", endline=True)

        exp_summary = Stats_experiment_summary(self.sorting_key, poly, dim, algo)
        exp_summary.set_tex_strings(tex_str_poly, tex_str_vol, tex_str_misc)
        exp_summary.set_stats(vol_estimates_errors_med, vol_estimates_errors_stdev, times_med, times_stdev)
        return exp_summary


#i################################################################################
# Main class
# Prepare Experiments_spec
#i################################################################################
class Project:
    def __init__(self, options):
        self.options = options
        self.exp_specs = Experiments_spec(self.options)

        # Results
        self.all_experiments = {}
        self.all_summaries = [] # list of tuples

    def prepare_exp_specs(self, mode):
        self.exp_specs = Experiments_spec(self.options, specfile)
        self.exp_specs.generate_experiment_specs()




    def dump_tex_summaries_into_tables(self, mode, summaries):
        # Arrange all summaries
        #ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
        # now sort by (polytope, dimension, algo)
        s = sorted(summaries, key = lambda x: (x.model, x.dim, x.algo))

        # dump one latex line for each table
        tex_volumes = ""
        tex_misc = ""
        for i in range(0, len(s)):
            # insert solid line when model changes
            if i>0 and s[i].model != s[i-1].model:
                tex_volumes += "\\hline\n"; tex_misc += "\\hline\n"
            # insert dashed line when dim changes -- but not model
            if i>0 and s[i].model == s[i-1].model and s[i].dim != s[i-1].dim:
                tex_volumes += "\\hdashline\n"; tex_misc += "\\hdashline\n"

            tex_volumes += s[i].tex_str_model + s[i].tex_str_volume + "\n"
            tex_misc    += s[i].tex_str_model + s[i].tex_str_misc + "\n"

        ofname_vol = "/home/fcazals/batch-%s-volumes.tex" % mode
        ofp = open(ofname_vol, "w")
        ofp.write(tex_volumes)
        ofp.close()

        ofname_misc = "/home/fcazals/batch-%s-misc.tex" % mode
        ofp = open(ofname_misc, "w")
        ofp.write(tex_misc)
        ofp.close()

    def scatter_plot(self, all_summaries_all_modes, xlabel, ylabel, xlog, ylog):
        markers_map = {"cube": "s", "isotropic_simplex": "^", "standard_simplex": "v"}
        algos_cmap = {"HAR-W500-4-2": "purple", "HAR-W500-4-2--DEBUG": 'purple',
                      "HMC-W250-0-0": 'blue',  "HMC-W250-0-0--DEBUG": 'blue',
                      "HMC-W250-1-1": 'green', "HMC-W250-1-1--DEBUG": 'green',
                      "HMC-W250-1-1DOT5":'red', "HMC-W250-1-1DOT5--DEBUG":'red',
                      "HVA-W250-0-0--DEBUG": 'yellow'}

        algos_cmap = {
            "HMC-Wa250-Wb0.0-Wc0.0-r0.1": 'cyan',
            'HMC-Wa250-Wb1.0-Wc1.5-r0.1': 'lightgreen',
            "HAR-Wa500-Wb4.0-Wc2.0": 'purple'}

        # algos_cmap = {
        #     "HMC-Wa250-Wb0.0-Wc0.0-r0.1": 'cyan',  "HMC-Wa250-Wb0.0-Wc0.0-r1.0": 'blue',
        #     "HMC-Wa250-Wb1.0-Wc1.5-r0.1": 'orange', "HMC-Wa250-Wb1.0-Wc1.5-r1.0": 'red',
        #     "HAR-Wa500-Wb4.0-Wc2.0": 'purple'}



        dims_map = {10: 1, 20: 2, 30: 3, 40:4, 50:5, 60:6, 70:7, 80:8, 90:9, 100: 10}

        plt.xlabel(xlabel)
        plt.ylabel(ylabel)

        if xlog:
            plt.xscale('log')
        if ylog:
            plt.yscale('log')

        for es in all_summaries_all_modes:
            if not(es.model == "cube" or es.model=="isotropic_simplex" or es.model=="standard_simplex"):
                continue

            # create data frame from map for each experiment
            dico = {}
            dico["x"] = [es.get_stat(xlabel)]
            dico["y"] =  [es.get_stat(ylabel)]

            df = pd.DataFrame(dico)
            # size = [ 2 * 4** dims_map[es.dim] ]
            size = [  (1.75)** dims_map[es.dim] ]
            color = [algos_cmap[es.algo]]
            m = markers_map[es.model]

            plt.scatter(df.x, df.y, s=size, c=color,  marker= m)
        #plt.show()
        ofname = "/home/fcazals/scatter-%s-%s-xlog%s-ylog%s.png" % (xlabel, ylabel, xlog, ylog)
        plt.savefig(ofname)
        plt.clf()

    def stats(self):
        # Collect all summaries
        #ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
        all_summaries_all_modes = [] # todo: here or above

        for  specfile in self.options.modes:
            mode = re.sub(".spec", "", os.path.split(specfile)[1])
            print(("=== Processing mode " + mode))

            # Prepare all exp specs
            self.exp_specs = Experiments_spec(self.options)
            specs = self.exp_specs.compute_specs_from_file(specfile)

            # results
            all_summaries_per_mode = [] # todo: here or above

            # Process all repeats for each experiment
            for spec in specs:
                exp_prefix = spec.get_exp_prefix()
                exp_dir = "%s/%s" % (self.options.oprefix, exp_prefix)
                exp_repeats = Stats_experiment_repeats(mode, exp_dir)
                self.all_experiments[exp_prefix] = exp_repeats

                # todo: use try - catch
                # latex
                exp_summary = exp_repeats.summarize_experiment()
                if exp_summary != "cannot":
                    all_summaries_per_mode.append( exp_summary )
                    all_summaries_all_modes.append( exp_summary )
                #pdb.set_trace()

                self.dump_tex_summaries_into_tables(mode, all_summaries_per_mode)
                exp_repeats.plot_annealing_schedule_for_repeats()
                # plot all annealing schedules for this experiment


        ## aggregated view
        self.dump_tex_summaries_into_tables("aggregated", all_summaries_all_modes)

        ## todo: process all_summaries_all_modes into scatter plot
        if self.options.stats>1:
            self.scatter_plot(all_summaries_all_modes, "error_med", "error_stdev", False, False)
            self.scatter_plot(all_summaries_all_modes, "time_med", "time_stdev", True, True)
            self.scatter_plot(all_summaries_all_modes, "error_med", "time_med", False, True)
            self.scatter_plot(all_summaries_all_modes, "error_stdev", "time_med", False, True)


    def run(self):

        # option Modes overwrites the individual spec files passed
        if self.options.Modes:
            self.options.modes = glob.glob ( self.options.Modes )
            print(self.options.modes)

        if self.options.run_estimate_volumes:

            if self.options.oprefix is None:
                sys.exit( "Error: output prefix with option -d is mandatory")

            matlab_run_options = [] # ALL options to be used
            for specfile in self.options.modes:
                mode = re.sub(".spec", "", specfile)
                print(("=== Processing mode " + mode))

                # Prepare all exp specs
                self.exp_specs = Experiments_spec(self.options)
                specs = self.exp_specs.compute_specs_from_file(specfile)

                # Run repeats for each of them
                for spec in specs:
                    matlab_run_options += spec.run_repeats()
                print("Num runs for this mode", len(matlab_run_options))

            proc_man = Process_manager(self.options, matlab_run_options)
            proc_man.run()

        if self.options.stats >0 :
            self.stats()


class Process_manager:

    def __init__(self, options, matlab_run_options):
        self.options = options
        self.matlab_run_options = matlab_run_options

    def run(self):

        processes = set()
        commands = []
        for matlab_r_option in self.matlab_run_options:
            cmd = "matlab -r \"%s\" -nodisplay &" % matlab_r_option
            if self.options.exe_type == "dry" or self.options.exe_type == "shell" :
                print("About to execute ",cmd)
                commands.append(cmd)
                continue
            else:
                # execute in parallel using self.options.max_processes processes
                processes.add(subprocess.Popen(["matlab", "-r", matlab_r_option, "-nodisplay"]))
                if len(processes) >= self.options.max_processes:
                    # in theory:wait for the completion of a child process
                    os.wait()
                    # A <- A\B
                    # poll() returns None if the process has not completed
                    # that is, remove from the set processes those which terminated
                    processes.difference_update([p for p in processes if p.poll()is not None])
        # wait for the remaining processes to terminate
        exit_codes = [p.wait() for p in processes]

        # dump cshell file
        csh = "echo \"block 0\"\n"; block = 0
        N = len(commands)//self.options.max_processes
        for i in range(0, len(commands)):
            if i>0 and i % self.options.max_processes == 0:
                csh += "wait\nsleep 10\n\necho \"block %s\"\n" % (i//self.options.max_processes)
            csh += commands[i] + "\n"
        csh += "wait"
        print("\n\n")
        print(csh)

        fp = open("sblprod-hmc-compute.csh", "w")
        fp.write(csh)
        fp.close()

#options
#i################################################################################

# ATT: % is the help="" must be double ie %%
parser = argparse.ArgumentParser(description='My parser')
parser.add_argument("-x", dest="exe_type", default="local",  help="Execution type: local (default), shell, dry")
parser.add_argument('-d', "--oprefix", dest="oprefix",  default=None, help="Output directory prefix")
parser.add_argument("-P", nargs='?', type=int, default=1, const=1,  dest="max_processes", help="Parallelism: number of processes")

parser.add_argument("-r", action="store_true", dest="run_estimate_volumes", default=False, help="Estimate volumes")
parser.add_argument("-m",  nargs='*', type=str, dest="modes", help="Mode: hmc-test har-test har-prod hmc1 hmc2 hmc3")
parser.add_argument("-L",  type=str, dest="Modes", help="Modes: files listing spec files")

parser.add_argument("-s", dest="stats",  nargs='?', type=int, const=2, default=0, help="Statistics 2:all 1:stats but no  plots")

parser.add_argument("-N",  dest="num_repeats", type=int, help="Num repeats. nb: overides the values passed in the spec file")

options = parser.parse_args()
proj   = Project(options)
proj.run()
