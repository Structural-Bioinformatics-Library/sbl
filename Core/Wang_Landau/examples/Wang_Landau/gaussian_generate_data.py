import subprocess


dims = [2,5,15]

num_r = 30
num_core = 2

num_start = 0

for dim in dims:
	for i in range(num_r):
		command = []
		for j in range(num_core):
			command.append(subprocess.Popen(['./gaussian_figures.exe','--output_names', str(num_start+num_core*i +j),'--dim', str(dim), '-n', str(10000000), '--splitting', str(0), '--proba_gaussian', str(0.1), '--cone', str(1), '--gaussian_sigma', str(0.1), '--flat_hist', str(0.01)]))
		for j in range(num_core):
			command[j].wait()
