import os
import subprocess
import sys

exe = "./boltzmann_energy_well_figures.exe"
num_cores = 2
num_r = 2 # num repeats

Ts = [0.05,100000,0.01,0.1]

num_start = 0
dim = 20

#num_steps = 10000000
num_steps = 10000
allow_bin_split = 0
proba_gaussian = 1
gaussian_sigma = 0.02
use_cone = 1
flat_hist = 0.1


for T in Ts:
    for i in range(num_r):
            # one output directory for each T
            odir_T = "odir-T%s" % T

            command = []
	    for j in range(num_cores):
                    cmd_opt = ""
                    cmd_opt += " --output_directory %s" % odir_T
                    cmd_opt += " --output_prefix %s" % (num_start+num_cores*i + j)
                    cmd_opt += " --dim %s -n %s" % (dim, num_steps)
                    cmd_opt += " --allow_splitting %s" % allow_bin_split
                    cmd_opt += " --proba_gaussian %s" % proba_gaussian
                    cmd_opt += " --gaussian_sigma %s" % gaussian_sigma
                    cmd_opt += " --use_cone %s" % use_cone
                    cmd_opt += " --flat_hist %s" % flat_hist
                    cmd_opt += " --T %s" % T

                    print(( "Running %s %s" % (exe,cmd_opt))); sys.exit()
                    cmd = subprocess.Popen(['./boltzmann_energy_well_figures.exe', cmd_opt])
	            command.append(cmd)
            for j in range(num_cores):
                    command[j].wait()
