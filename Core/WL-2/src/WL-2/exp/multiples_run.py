import subprocess

num_r = 1

for i in range(num_r):
	command1 = subprocess.Popen(['./dialanine_figure_darting.exe','--output_names', str(6*i)])
	command2 = subprocess.Popen(['./dialanine_figure_darting.exe','--output_names', str(6*i+1)])
	command3 = subprocess.Popen(['./dialanine_figure_darting.exe','--output_names', str(6*i+2)])
	command4 = subprocess.Popen(['./dialanine_figure_darting.exe','--output_names', str(6*i+3)])
	command5 = subprocess.Popen(['./dialanine_figure_darting.exe','--output_names', str(6*i+4)])
	command6 = subprocess.Popen(['./dialanine_figure_darting.exe','--output_names', str(6*i+5)])
	command1.wait()
	command2.wait()
	command3.wait()
	command4.wait()
	command5.wait()
	command6.wait()
	
