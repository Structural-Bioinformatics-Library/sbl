import subprocess


dim = 20

# xfc num_r = 20
num_r = 2

num_core = 2
Ts = [0.05,100000,0.01,0.1]

num_start = 0

#num_step = 10000000
num_step = 100000

for T in Ts:
	for i in range(num_r):
		command = []
		for j in range(num_core):
			command.append(subprocess.Popen(['./boltzmann_energy_well_figures.exe','--output_prefix', str(num_start+num_core*i +j),'--dim', str(dim), '-n', str(10000000), '--allow_splitting', str(0), '--proba_gaussian', str(1), '--use_cone', str(0), '--gaussian_sigma', str(0.02), '--flat_hist', str(0.1), '--T', str(T)]))
		for j in range(num_core):
			command[j].wait()
