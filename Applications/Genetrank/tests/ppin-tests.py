#!/usr/bin/python3

import pandas as pd
import numpy as np
import matplotlib.cm as cm
import matplotlib.colors as colors
import matplotlib.pyplot as plt
import argparse
import sys

import os
import subprocess
import shutil
# from SBL import SBL_Genetrank
from SBL import SBL_pytools
from SBL_pytools import SBL_pytools as sblpyt

from SBL import SBL_Genetrank_gene_to_protein
from SBL_Genetrank_gene_to_protein import *

from SBL import SBL_Genetrank_simulation
from SBL_Genetrank_simulation import *

from SBL import SBL_Genetrank_simulation_statistics
from SBL_Genetrank_simulation_statistics import Genetrank_simulation_visualizations

from SBL import SBL_Genetrank_gene_radar_scatter_plot
from SBL_Genetrank_gene_radar_scatter_plot import Genetrank_gene_radar, Genetrank_gene_radar_scatter_plot


class Genetrank_tests:

    def __init__(self, options):
        self.options = options

    def instantiate_simulation(self):
        odir = "../demos/test5s"
        os.system( ("mkdir -p %s" % odir))

        simulation_input = Genetrank_simulation_input(
            ppin_file_path='../demos/data/MINT-ppin-human-july-2019-weighted-acyclic.in',
            sources_file_path='../demos/data/proteins-sources-example-5-entries.in',
            targets_file_path='../demos/data/proteins-targets-apoptosis-10-entries.in',
            pathways_dir_path='../demos/data/pathways',
            restart_probability=0.3
        )

        simulation = Genetrank_simulation(
            simulation_input = simulation_input,
            output_path = odir
        )

        return simulation

    def test_preprocessing(self):
        genes  = [line.rstrip() for line in open("../demos/data/proteins-targets-apoptosis-103-entries.in").readlines()]
        print(genes)
        translator = Genetrank_GeneProteinTranslator('hsapiens', direction='protein2gene')
        translations = translator.translate(genes)
        print(translations)
        translations.summary()

    def test_markov_chains_generation(self):
        simulation = self.instantiate_simulation()

        simulation.generate_markov_chains()

    def test_hit_vectors_calculations(self):
        simulation = self.instantiate_simulation()

        simulation.calculate_hit_probabilities()

    def test_calculate_scores(self):
        simulation = self.instantiate_simulation()

        print(simulation.calculate_scores().head())

    def test_generate_hit_probability_vector_visu(self):
        simulation_visus = PPIN_simulation_visualizations(self.instantiate_simulation())
        simulation_visus.generate_hit_probability_curves(2, output_file_name='hit_probabilities_vectors.pdf', show=True)

    def test_generate_score_vector_visu(self):
        simulation_visus = PPIN_simulation_visualizations(self.instantiate_simulation())
        simulation_visus.generate_score_curves(2, output_file_name='score_vectors.pdf', show=True)

    def test_generate_score_histogram(self):
        simulation_visus = PPIN_simulation_visualizations(self.instantiate_simulation())
        simulation_visus.generate_score_distribution_histogram(output_file_name='score_histogram.pdf', show=True, logscale=True)

    def test_generate_score_gene_radar(self):
        simulation_visus = PPIN_simulation_visualizations(self.instantiate_simulation())
        simulation_visus.generate_gene_score_radar('SIVA1')

    def test_generate_score_gene_radar_scatter(self):
        simulation_visus = PPIN_simulation_visualizations(self.instantiate_simulation())
        simulation_visus.generate_gene_score_radar_scatter_plot('../demos/data/gene_logFC_logCPM.csv')

    def run(self):

        # Test the translation from gene to protein, or vice-versa
        if "preproc" in self.options.keywords:
            self.test_preprocessing()

        # Steps 1-3
        # Generation of all Markov chains: one persource, MC used for the normalization
        if "markov" in self.options.keywords:
            self.test_markov_chains_generation()
            # Hit vectors calculated from MCs
            self.test_hit_vectors_calculations()
            # Scores calculated as hit probability / centrality
            self.test_calculate_scores()

        # Visualizations
        if "visu" in self.options.keywords:
            self.test_generate_hit_probability_vector_visu()
            self.test_generate_score_vector_visu()
            self.test_generate_score_histogram()

        # Gene Radar Scatter Plot
        if "radar" in self.options.keywords:
            self.test_generate_score_gene_radar()
            self.test_generate_score_gene_radar_scatter()

#options
#i################################################################################

# ATT: % is the help="" must be double ie %%
parser = argparse.ArgumentParser(description='My parser')
parser.add_argument("-k", "--keywords", nargs='+', dest="keywords", help="Keywords for unit tests: preproc markov visu radar")

options = parser.parse_args()
proj   = Genetrank_tests(options)
proj.run()
