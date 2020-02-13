import os
import subprocess
from SBL import figures_for_frechet
import numpy as np
import argparse

parser = argparse.ArgumentParser(description='Reproduce frechet experiments.')
parser.add_argument('-d','--results_directory', metavar='d', type=str,
                    help='path to the folder where results will be stored')

args = parser.parse_args()

command="sbl-Frechet-mean-using-interval-NT.exe -o"+  args.results_directory+" -v"
process = subprocess.Popen(command, shell=True, stdout=subprocess.PIPE)
process.wait()
table_var=np.loadtxt('../demos/data/vars-star-vs-bar.txt')
figures_for_frechet.theta_star_vs_bar_figure(table_var,'var-star-vs-bar.pdf')



