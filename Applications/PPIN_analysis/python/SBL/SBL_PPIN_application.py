# Load as follows
#from SBL import SBL_PPIN_st_statistics
# from SBL_PPIN_st_statistics import SBL_PPIN_st_statistics sblppinstats
# help(sblpyt)
#
# Use as follows
# sblppinstats.function(args)

import matplotlib.pyplot as plt
import matplotlib.cm as cm
import numpy as np
import pandas as pd

import pdb
import re  # regular expressions
import sys  # misc system
import os
import time

import subprocess
import shutil
from pathlib import Path

from SBL_PPIN_simulation_statistics import *

from SBL_PPIN_simulation import PPIN_simulation_input, PPIN_simulation

from SBL import SBL_pytools
from SBL_pytools import SBL_pytools as sblpyt
from SBL_pytools import SBL_pytools_latex as sblpytlat

from itertools import product


class PPIN_application:
    def __init__(self, output_directory):
        self.output_directory = output_directory
        if not os.path.exists(self.output_directory):
            cmd = 'mkdir -p %s' % output_directory
            print('Creating Application output directory (cmd = %s)' % cmd)
            os.system(cmd)

        self.ppin_file_paths = []
        self.sources_file_paths = []
        self.targets_file_paths = []
        self.pathways_dir_paths = []
        self.restart_probabilities = []

        self.inputs = []
        self.simulations = []

    def add_ppin_file(self, ppin_file_path):
        assert os.path.exists(ppin_file_path), 'File not found %s' % ppin_file_path
        self.ppin_file_paths.append(ppin_file_path)

    def add_sources_file(self, sources_file_path):
        assert os.path.exists(sources_file_path), 'File not found %s' % sources_file_path
        self.sources_file_paths.append(sources_file_path)

    def add_targets_file(self, targets_file_path):
        assert os.path.exists(targets_file_path), 'File not found %s' % targets_file_path
        self.targets_file_paths.append(targets_file_path)

    def add_pathways_dir(self, pathways_dir_path):
        assert os.path.exists(pathways_dir_path), 'File not found %s' % pathways_dir_path
        self.pathways_dir_paths.append(pathways_dir_path)

    def add_restart_probability(self, restart_probability):
        assert restart_probability >= 0 and restart_probability < 1, 'Restart probability must be in the range [0, 1['
        self.restart_probabilities.append(restart_probability)

    def generate_inputs(self):
        self.inputs = [PPIN_simulation_input(ppin, sources, targets, pathways, r) for ppin, sources, targets, pathways, r in product(self.ppin_file_paths, self.sources_file_paths, self.targets_file_paths, self.pathways_dir_paths, self.restart_probabilities)]

    def instantiate_simulations(self):
        self.simulations = [PPIN_simulation(simulation_input, self.output_directory) for simulation_input in self.inputs]

    def generate_markov_chains(self):
        for simulation in self.simulations:
            simulation.generate_markov_chains()
    
    def calculate_hit_probabilities(self):
        for simulation in self.simulations:
            simulation.calculate_hit_probabilities()
    
    def calculate_scores(self):
        for simulation in self.simulations:
            simulation.calculate_scores()

    def run_simulations(self):
        self.generate_inputs()
        self.instantiate_simulations()

        for simulation in self.simulations:
            simulation.run()

    def generate_gene_radar_scatter_plots(self, logFC_logCPM_file_path):
        for simulation in self.simulations:
            simulation_visualizations = PPIN_simulation_visualizations(simulation)
            simulation_visualizations.generate_gene_score_radar_scatter_plot(logFC_logCPM_file_path)
    
    def get_simulation(self, ppin_file_path, sources_file_path, targets_file_path, pathways_dir_path, restart_probability):
        simulation_input = PPIN_simulation_input(
            ppin_file_path,
            sources_file_path,
            targets_file_path,
            pathways_dir_path,
            restart_probability
        )

        if simulation_input not in self.inputs:
            raise KeyError
            
        # Here we can return a new instance of PPIN_simulation
        # because the simulation doesn't depend on internal state
        # since all the important files are saved to disk, or created from
        # the files saved to disk
        return PPIN_simulation(simulation_input, output_path=self.output_directory)

    def get_simulation_results(self, ppin_file_path, sources_file_path, targets_file_path, pathways_dir_path, restart_probability):
        return self.get_simulation(ppin_file_path, sources_file_path, targets_file_path, pathways_dir_path, restart_probability).results