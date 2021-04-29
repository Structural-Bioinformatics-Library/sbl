import subprocess

dim = str(25)
num_pts = str(10000000)

num_r = 2

for i in range(num_r):

	#-d 20 -n 1000000 --proba_gaussian 1 --cone 0 --gaussian_sigma 0.5
	command1 = subprocess.Popen(['./non_isotrop_energy_well_figures.exe','-d', dim,'-n', num_pts, '--use_cone','1', '--proba_gaussian','0','--gaussian_sigma','0.5','--allow_splitting','0','--output_prefix',str(i)])
	command2 = subprocess.Popen(['./non_isotrop_energy_well_figures.exe','-d', dim,'-n', num_pts, '--use_cone','0', '--proba_gaussian','0','--gaussian_sigma','0.5','--allow_splitting','0','--output_prefix',str(i)])
	command3 = subprocess.Popen(['./non_isotrop_energy_well_figures.exe','-d', dim,'-n', num_pts, '--use_cone','0', '--proba_gaussian','1','--gaussian_sigma','1','--allow_splitting','0','--output_prefix',str(i)])
	command4 = subprocess.Popen(['./non_isotrop_energy_well_figures.exe','-d', dim,'-n', num_pts, '--use_cone','0', '--proba_gaussian','1','--gaussian_sigma','0.1'  ,'--allow_splitting','0','--output_prefix',str(i)])
	command5 = subprocess.Popen(['./non_isotrop_energy_well_figures.exe','-d', dim,'-n', num_pts, '--use_cone','0', '--proba_gaussian','1','--gaussian_sigma','0.01','--allow_splitting','0','--output_prefix',str(i)])
	command1.wait()
	command2.wait()
	command3.wait()
	command4.wait()
	command5.wait()
		
