#!/usr/bin/python

import pandas as pd
import numpy as np
import matplotlib.cm as cm
import matplotlib.colors as colors
import matplotlib.pyplot as plt

import os
import subprocess
import shutil
from SBL import SBL_PPIN_analysis
from SBL import SBL_pytools
from SBL_pytools import SBL_pytools as sblpyt

from SBL import SBL_PPIN_gene_to_protein
from SBL_PPIN_gene_to_protein import *

from SBL import SBL_PPIN_experiment
from SBL_PPIN_experiment import *

from SBL import SBL_PPIN_gene_radar_scatter_plot
from SBL_PPIN_gene_radar_scatter_plot import PPIN_gene_radar, PPIN_gene_radar_scatter_plot

def instantiate_project():
    odir = "../demos/test5s"
    if os.path.exists(odir):
        pass
        #os.system( ("rm -rf %s" % odir))
    os.system( ("mkdir -p %s" % odir))

    pgo = PPIN_general_options()
    pgo.set("odir_main", odir)
    pgo.set("ifn_ppi_graph", "../demos/data/MINT-ppin-human-july-2019-weighted-acyclic.in")
    pgo.set("ifn_sources",  "../demos/data/proteins-sources-example-5-entries.in")
    pgo.set("ifn_targets", "../demos/data/proteins-targets-apoptosis-10-entries.in")
    pgo.set("idn_pathways", "../demos/data/pathways")
    pgo.set("restart_proba", [0.01, 0.3])
    pgo.set("sym_mode", ['ST', 'TS'])

    proj = PPIN_analysis(pgo)
    proj.prepare_input_output_directories()

    return proj

def get_scores_df():
    proj = instantiate_project()
    proj.unify_st_ts_scores()
    pairwise_scores = proj.unified_scores[0.3]

    pairwise_scores = pairwise_scores[pairwise_scores['Score_XP'] > 0]
    pairwise_scores = pairwise_scores[pairwise_scores['Score_PX'] > 0]
    pairwise_scores.head()

    sources = pairwise_scores['Source'].to_list()
    targets = pairwise_scores['Target'].to_list()

    translator = PPIN_GeneProteinTranslator('hsapiens', direction='protein2gene')
    source_translations = pd.DataFrame.from_dict(translator.translate(sources, ignore_variant=True).get_successful())
    source_translations.columns = ['Source Protein', 'Source Gene']
    target_translations = pd.DataFrame.from_dict(translator.translate(targets, ignore_variant=True).get_successful())
    target_translations.columns = ['Target Protein', 'Target Gene']

    target_translations.head()

    pairwise_scores = pd.merge(pairwise_scores, source_translations, left_on='Source', right_on='Source Protein', how='inner')
    pairwise_scores = pd.merge(pairwise_scores, target_translations, left_on='Target', right_on='Target Protein', how='right')

    pairwise_scores = pairwise_scores[['Source', 'Source Gene', 'Target', 'Target Gene', 'Score_XP', 'Score_PX']]
    pairwise_scores.columns = ['Source (Protein)', 'Source (Gene)', 'Target (Protein)', 'Target (Gene)', 'XP', 'PX']
    print(pairwise_scores.head())

    pairwise_scores['XP (logscale)'] = np.log(pairwise_scores['XP'])
    pairwise_scores['PX (logscale)'] = np.log(pairwise_scores['PX'])

    return pairwise_scores

def test_preprocessing():
    genes  = [line.rstrip() for line in open("../demos/data/proteins-targets-apoptosis-103-entries.in").readlines()]
    print(genes)
    translator = PPIN_GeneProteinTranslator('hsapiens', direction='protein2gene')
    translations = translator.translate(genes)
    print(translations)
    translations.summary()

def test_markov_chains_generation():
    proj = instantiate_project()

    proj.generate_markov_chains()

def test_hit_vectors_calculations():
    proj = instantiate_project()

    proj.calculate_hit_vectors()

def test_statistics_and_visualizations_generation():
    proj = instantiate_project()

    proj.generate_statistics_and_visualizations()

def test_unify_st_ts_scores():
    proj = instantiate_project()

    proj.unify_st_ts_scores()

def test_generate_score_gene_radar():
    pairwise_scores = get_scores_df()

    max_score = pairwise_scores[['XP (logscale)', 'PX (logscale)']].max(axis=1).max()
    min_score = pairwise_scores[['XP (logscale)', 'PX (logscale)']].min(axis=1).min()

    norm = colors.Normalize(vmin=min_score, vmax=max_score)
    cmap = cm.get_cmap('Reds')

    for gene, group in pairwise_scores.groupby('Source (Gene)'):
        group = group.sort_values(by='XP (logscale)', ascending=False)
        gene_radar = PPIN_gene_radar(gene, group[['Target (Gene)', 'XP (logscale)', 'PX (logscale)']].set_index('Target (Gene)'), norm, cmap)
        gene_radar.show()
        gene_radar.save()
        plt.clf()
        break

def test_generate_score_gene_radar_scatter():
    pairwise_scores = get_scores_df()
    logFC_logCPM_df = pd.read_csv('../demos/data/gene_logFC_logCPM.csv').set_index('Gene')

    pairwise_scores_log = pairwise_scores[['Source (Gene)', 'Target (Gene)', 'XP (logscale)', 'PX (logscale)']].sort_values(by='XP (logscale)', ascending=False)
    pairwise_scores_log.columns = ['Source', 'Target', 'XP (logscale)', 'PX (logscale)']
    gene_radar_scatter_plot = PPIN_gene_radar_scatter_plot(dimensions=(250, 200), logFC_logCPM_df=logFC_logCPM_df, pairwise_results_df=pairwise_scores_log, cmap=cm.get_cmap('Reds'))
    gene_radar_scatter_plot.save('score_radar_scatter-r30.pdf')


# Individual tests

# Test the translation from gene to protein, or vice-versa
# test_preprocessing()

# Generation of all Markov chains: one persource, MC used for the normalization
test_markov_chains_generation()

# test_hit_vectors_calculations()
# test_statistics_and_visualizations_generation()
# test_unify_st_ts_scores()
# test_generate_score_gene_radar()
# test_generate_score_gene_radar_scatter()
