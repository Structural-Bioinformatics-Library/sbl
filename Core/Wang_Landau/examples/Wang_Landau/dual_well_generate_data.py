import subprocess

dim = 30
num_steps = 1000000

c1 = subprocess.Popen(['./dual_energy_well_figures.exe','--proba_darting',str(0),'--dim',str(dim),'--num_steps',str(num_steps)])
c2 = subprocess.Popen(['./dual_energy_well_figures.exe','--proba_darting',str(0.5),'--dim',str(dim),'--num_steps',str(num_steps)])
c1.wait()
c2.wait()