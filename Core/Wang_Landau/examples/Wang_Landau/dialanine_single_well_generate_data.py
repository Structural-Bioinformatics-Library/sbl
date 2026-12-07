import subprocess

num_r = 1
num_core = 1

for i in range(num_r):
	command = []
	for j in range(num_core):
		command.append(subprocess.Popen(['./dialanine_figure_single_well.exe','--output_prefix', 'no-cone'+str(num_core*i +j)]))
	for j in range(num_core):
		command[j].wait()
