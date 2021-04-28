#!/usr/bin/python33

from optparse import OptionParser
import sys
import glob, os
import matplotlib.pyplot as plt
from scipy.stats import linregress
import numpy as np
import pdb
import re
import csv
import pylab
import pdb
import subprocess
import shutil # python3 3 only

from SBL import WL_ATM_plot


# Toolbox
#i################################################################################
def find_files_in_directory(odir, name_tag):
        cmd = "find %s -name \"*%s*\"" % (odir, name_tag)
        files = os.popen(cmd).readlines()
        files_list = []
        for file in files:
                #print file.rstrip()
                files_list.append(file.rstrip())
        return files_list

#print(find_files_in_directory("odir_T0.01", "Ieps"))
#sys.exit()

def find_directories_with_name_tag(odir, name_tag):
        T_regex = re.compile("T(-?[\d\.]+)")
        pairs = []
        #print("Directories")
        cmd = "ls -d *%s*" % name_tag
        for dir in os.popen(cmd).readlines():
                dir = dir.rstrip()
                T_rem = T_regex.search(dir)
                if T_rem:
                        pairs.append( (dir, T_rem.group(1)) )
        return pairs

# Generating data
#i################################################################################
class WL_Boltzmann_data_generator:

        def __init__(self, dim, Ts, num_steps, num_repeats):
                self.dim = dim
                self.Ts = Ts
                self.num_steps = num_steps
                self.num_repeats = num_repeats

        def run(self):
                print(os.getcwd())
                exe = shutil.which("boltzmann_energy_single_well_figures.exe")
                print( ("Using executable  %s" % exe) )
                if not exe:
                        sys.exit("Exe not found; exiting")

                num_cores = 2
                num_start = 0

                allow_bin_split = 0
                proba_gaussian = 1
                gaussian_sigma = 0.02
                use_cone = 1
                flat_hist = 0.1

                msg = "Computing at the following temperatures: %s" % str(self.Ts)
                print(msg)
                for T in self.Ts:
                    for i in range(self.num_repeats):
                            msg = "T = %s; repeat num %s out of %s" % (T, i+1, self.num_repeats)
                            print(msg)
                            # one output directory for each T
                            odir_T = "odir_T%s" % T

                            command = []
                            for j in range(num_cores):
                                    cmd_opt = ['boltzmann_energy_single_well_figures.exe']
                                    cmd_opt.append('--output_directory')
                                    cmd_opt.append(str(odir_T))
                                    cmd_opt.append('--output_prefix')
                                    cmd_opt.append(str(num_start+num_cores*i + j))
                                    cmd_opt.append('--dim')
                                    cmd_opt.append(str(self.dim))
                                    cmd_opt.append('--num_steps')
                                    cmd_opt.append(str(self.num_steps))
                                    cmd_opt.append('--allow_splitting')
                                    cmd_opt.append(str(allow_bin_split))
                                    cmd_opt.append('--proba_gaussian')
                                    cmd_opt.append(str(proba_gaussian))
                                    cmd_opt.append('--gaussian_sigma')
                                    cmd_opt.append(str(gaussian_sigma))
                                    cmd_opt.append('--use_cone')
                                    cmd_opt.append(str(use_cone))
                                    cmd_opt.append('--flat_hist')
                                    cmd_opt.append(str(flat_hist))
                                    cmd_opt.append('--T')
                                    cmd_opt.append(str(T))

                                    cmd = subprocess.Popen(cmd_opt)
                                    command.append(cmd)
                            for j in range(num_cores):
                                    command[j].wait()
                print("Data generation over")

# Plots
#i################################################################################
class WL_Boltzmann_plotter:

        # relative std dev
        #ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
        @staticmethod
        def fig_relative_std_dev(odir_tag,dim):
                plt.figure()
                y = []
                boxnames = []
                dir_T_pairs = find_directories_with_name_tag(".",odir_tag)
                for pair in dir_T_pairs:
                        dir_name = pair[0]
                        T = pair[1]
                        #print(T)
                        boxnames.append('T = ' + str(T))
                        Itot = []
                        for fn in find_files_in_directory(dir_name, "Ieps"):
                                Ieps = []
                                with open(fn) as f:
                                        res = [[float(x) for x in line.split()] for line in f]
                                #print(res)
                                Ieps = np.array(res)[1:len(res),0]
                                Itot.append(Ieps)
                        Itot = np.array(Itot)
                        #print(Itot)
                        Imean = np.mean(Itot,0)
                        Ivar = np.var(Itot,0)
                        Isd = np.sqrt(Ivar)
                        Icoef_var = Isd / Imean
                        #print(Icoef_var)
                        meanIcoef_var = np.mean(Icoef_var)
                        y.append(meanIcoef_var)
                plt.figure()
                #plt.plot(y,'x')
                plt.bar(range(len(dir_T_pairs)),y,tick_label = boxnames)
                plt.yscale('log')
                plt.ylabel('mean relative standard deviation')
                #plt.tick_label(Ts)
                #plt.show()
                ofn = "Boltzmann_well_Ieps_rsd_dim_" + str(dim)+ ".pdf"
                plt.savefig(ofn)


        # Error wrt Lebesgue measure
        #ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
        @staticmethod
        def fig_error_wrt_Lebesgue(odir_tag,dim):
                plt.figure()
                for pair in find_directories_with_name_tag(".",odir_tag):
                        dir_name = pair[0]
                        T = pair[1]

                        I_res = []
                        steps = []
                        num = len(find_files_in_directory(dir_name, "integral"))
                        #print(num)

                        for fn in find_files_in_directory(dir_name, "integral"):
                                with open(fn) as f:
                                        steps = []
                                        for a in [[float(x) for x in line.split()] for line in f]:
                                                steps.append(a[0])

                        for fn in find_files_in_directory(dir_name, "integral"):
                                #print(fn)
                                with open(fn) as f:
                                        I_res.append([[float(x) for x in line.split()] for line in f])


                        I_err = np.zeros((len(steps),num))

                        for i in range(num):
                                for j in range(len(steps)):
                                        I_err[j,i] = I_res[i][j][1]

                        #print("T = ",T)
                        #print(I_err)
                        #print(I_res)
                        #print(steps)
                        plt.plot(steps,np.median(I_err,1),label = 'T = ' + str(T))
                plt.xlabel('number of steps')
                plt.ylabel('median relative error')
                plt.title('errors for potential well, dimension '+str(dim))
                #plt.ylim(0,2)
                plt.xscale('log')
                plt.yscale('log')
                plt.legend()

                ofn = "Boltzmann_well_error_dim_" + str(dim)+ ".pdf"
                plt.savefig(ofn)




        # climbs
        #ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
        @staticmethod
        def fig_climbing_times(odir_tag,dim):
                plt.figure()
                L = []
                boxnames = []
                for pair in find_directories_with_name_tag(".",odir_tag):
                        dir_name = pair[0]
                        T = pair[1]
                        res = []
                        climbs = []
                        for fn in find_files_in_directory(dir_name, "climbs"):
                                with open(fn) as f:
                                        res = [[float(x) for x in line.split()] for line in f]
                                        for r in res:
                                                if(r[1] - r[0]>30):
                                                        climbs.append(r[1]-r[0])
                        L.append(climbs)
                        boxnames.append('T = ' + str(T))
                fig = plt.figure()
                ax=fig.add_subplot(1,1,1)
                ax.boxplot(L,showfliers = False)
                pylab.xticks([1,2,3,4],boxnames)
                plt.ylabel('number of steps')
                plt.title('climb times for potential well, dimension '+str(dim))

                ofn = "Boltzmann_well_climbs_dim_" + str(dim)+ ".pdf"
                plt.savefig(ofn)




        # Condition number
        #ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
        @staticmethod
        def fig_condition_number(odir_tag,dim):
                plt.figure()
                L = []
                boxnames = []
                for pair in find_directories_with_name_tag(".",odir_tag):
                        dir_name = pair[0]
                        T = pair[1]

                        conds = []
                        for fn in find_files_in_directory(dir_name, "cond"):
                                with open(fn) as f:
                                        res = [[float(x) for x in line.split()] for line in f]
                                conds.append(res[0][0])
                        L.append(conds)
                        boxnames.append('T = ' + str(float(T)))
                fig = plt.figure()
                #print(L)
                ax=fig.add_subplot(1,1,1)
                ax.boxplot(L,showfliers = False)
                pylab.xticks([1,2,3,4],boxnames)
                plt.ylabel('condition number')
                plt.yscale('log')
                ofn = "Boltzmann_well_condition_dim_" + str(dim)+ ".pdf"
                plt.savefig(ofn)

        # Aggregated transition matrices
        #ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
        @staticmethod
        def fig_ATMs(odir_tag,dim):
                for pair in find_directories_with_name_tag(".",odir_tag):
                        dir_name = pair[0]
                        T = pair[1]
                        for fn in find_files_in_directory(dir_name, "connectivity"):
                                WL_ATM_plot.plot_matrix(fn,'Connectivity_T'+str(T)+'.pdf',False,vmin = 10**(-9),title = 'T = ' + str(T))
                                break #only one ATM plot per T
