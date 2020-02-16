import os
import subprocess
from SBL import figures_for_frechet
import numpy as np
import argparse

parser = argparse.ArgumentParser(description='Reproduce frechet experiments.')
parser.add_argument('-d','--results_directory', metavar='d', type=str,
                    help='path to the folder where results will be stored')

args = parser.parse_args()

#Compare variance of resultant  with Frechet mean on random sets
command="test.exe -o"+  args.results_directory+" -v"
process = subprocess.Popen(command, shell=True, stdout=subprocess.PIPE)
process.wait()
table_var=np.loadtxt('../demos/data/vars-star-vs-bar.txt')
figures_for_frechet.theta_star_vs_bar_figure(table_var,'var-star-vs-bar.pdf')

#launch tests on interval types
command="test.exe -o"+  args.results_directory+" -i"
process = subprocess.Popen(command, shell=True, stdout=subprocess.PIPE)
process.wait()
figures_for_frechet.interval_type_figure('local-root-interval-types.txt','local-minimas-interval-type.pdf',False)
figures_for_frechet.interval_type_figure('global-root-interval-types.txt','local-minimas-interval-type.pdf',True)



