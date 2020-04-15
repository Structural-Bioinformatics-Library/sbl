import subprocess



num_r = 20
num_core = 2

num_start = 0

for i in range(num_r):
	command = []
	for j in range(num_core):
		command.append(subprocess.Popen(['./Ising_figures.exe','--output_prefix', str(num_start+num_core*i +j), '-n', str(100000000), '--flat_hist', str(0.05)]))
	for j in range(num_core):
		command[j].wait()
