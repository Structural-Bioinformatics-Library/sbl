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
num_steps = 1000000
allow_bin_split = 0
proba_gaussian = 1
gaussian_sigma = 0.02
use_cone = 1
flat_hist = 0.1



for T in Ts:
    for i in range(num_r):
            # one output directory for each T
            odir_T = "odir_T%s" % T

            command = []
	    for j in range(num_cores):
                    cmd_opt = ['./boltzmann_energy_well_figures.exe']
                    cmd_opt.append('--output_directory')
                    cmd_opt.append(str(odir_T))
                    cmd_opt.append('--output_prefix')
                    cmd_opt.append(str(num_start+num_cores*i + j))
                    cmd_opt.append('--dim')
                    cmd_opt.append(str(dim))
                    cmd_opt.append('--num_steps')
                    cmd_opt.append(str(num_steps))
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
