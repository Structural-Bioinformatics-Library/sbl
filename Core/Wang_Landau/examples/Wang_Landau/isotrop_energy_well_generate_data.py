import subprocess

dim = str(25)
num_pts = str(10000000)

num_r = 30

for i in range(num_r):

	#-d 20 -n 1000000 --proba_gaussian 1 --cone 0 --gaussian_sigma 0.5
	command1 = subprocess.Popen(['./isotrop_energy_well_figures.exe','-d', dim,'-n', num_pts, '--cone','1', '--proba_gaussian','0','--gaussian_sigma','0.5','--splitting','0'])
	command2 = subprocess.Popen(['./isotrop_energy_well_figures.exe','-d', dim,'-n', num_pts, '--cone','0', '--proba_gaussian','0','--gaussian_sigma','0.5','--splitting','0'])
	command3 = subprocess.Popen(['./isotrop_energy_well_figures.exe','-d', dim,'-n', num_pts, '--cone','0', '--proba_gaussian','1','--gaussian_sigma','0.5','--splitting','0'])
	command4 = subprocess.Popen(['./isotrop_energy_well_figures.exe','-d', dim,'-n', num_pts, '--cone','0', '--proba_gaussian','1','--gaussian_sigma','0.1'  ,'--splitting','0'])
	command5 = subprocess.Popen(['./isotrop_energy_well_figures.exe','-d', dim,'-n', num_pts, '--cone','0', '--proba_gaussian','1','--gaussian_sigma','0.05','--splitting','0'])
	command1.wait()
	command2.wait()
	command3.wait()
	command4.wait()
	command5.wait()
		
