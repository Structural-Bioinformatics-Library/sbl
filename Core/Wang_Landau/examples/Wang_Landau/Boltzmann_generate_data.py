import os
import subprocess



# xfc num_r = 20
num_r = 2

num_core = 2
Ts = [0.05,100000,0.01,0.1]

num_start = 0

#num_step = 10000000
dim = 20
num_steps = 10000
allow_bin_split = 0
proba_gaussian = 1
gaussian_sigma = 0.02
use_cone = 1
flat_hist = 0.1


for T in Ts:
    for i in range(num_r):
        odir_T = "odir-T%s" % T
        command = []
	for j in range(num_core):
#            cmd_str = "./boltzmann_energy_well_figures.exe"
            cmd_str = ""
            cmd_str += " --output_directory %s" % odir_T
            cmd_str += " --output_prefix %s" % (num_start+num_core*i + j)
            cmd_str += " --dim %s -n %s" % (dim, num_steps)
            cmd_str += " --allow_splitting %s" % allow_bin_split
            cmd_str += " --proba_gaussian %s" % proba_gaussian
            cmd_str += " --gaussian_sigma %s" % gaussian_sigma
            cmd_str += " --use_cone %s" % use_cone
            cmd_str += " --flat_hist %s" % flat_hist
            cmd_str += " --T %s" % T
            print(cmd_str)
            #cmd = subprocess.Popen([cmd_str])
            cmd = subprocess.Popen(['./boltzmann_energy_well_figures.exe', cmd_str])
            #cmd = os.popen(cmd_str)
	    command.append(cmd)

	    for j in range(num_core):
		    command[j].wait()
