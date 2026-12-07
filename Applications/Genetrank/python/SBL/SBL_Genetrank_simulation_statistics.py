#from __future__ import annotations
import os
import math
import numpy as np
import pandas as pd
import matplotlib.cm as cm
import matplotlib.colors as colors
import matplotlib.colors
import matplotlib.pyplot as plt
from scipy.stats import mannwhitneyu

from SBL_Genetrank_gene_radar_scatter_plot import Genetrank_gene_radar, Genetrank_gene_radar_scatter_plot
from SBL_Genetrank_simulation import Genetrank_simulation

##\sbl_add_package_main_class{Genetrank,SBL::SBL_PPIN_simulation_statistics::PPIN_simulation_visualizations,
##                            Generation of visualization for the results of a simulation,
##                            Generation of the statistical and exploratory visualizations of the results of an instance of a simulation
##}
class Genetrank_simulation_visualizations:

    ## \name Constructions
    ## @{

    ## Default constructor
    def __init__(self, simulation: Genetrank_simulation):
        self.simulation = simulation

        if not os.path.isdir('%s/figures' % self.simulation.output_path):
            cmd = 'mkdir -p %s/figures' % self.simulation.output_path
            print('Creating figures directory in base directory (cmd = %s)' % cmd)
            os.system(cmd)

        self.output_dir = '%s/figures/r%.2f' % (self.simulation.output_path, self.simulation.simulation_input.restart_probability)
        if not os.path.isdir(self.output_dir):
            cmd = 'mkdir -p %s' % self.output_dir
            print('Creating figures directory for r=%.2f (cmd = %s)' % (self.simulation.simulation_input.restart_probability, cmd))
            os.system(cmd)

    ## @}
    ## \name Internal Methods
    ## @{

    ## Given a pandas.DataFrame containing 'Source' and 'Target' as columns, generate one plot for each different source, with targets as the x-axis, and the given column as the y-axis
    def plot_column_by_source(self, df: pd.DataFrame, column: str, n_sources_to_display=None, show=False, output_file_name=None):
        plt.clf()

        if n_sources_to_display is None: n_sources_to_display = len(df['Source'].unique())

        ax = plt.subplot2grid((1, 1), (0, 0))

        df['max'] = df.groupby('Source')[column].transform('max')
        hp_by_source_sorted = df.sort_values('max', ascending=False).drop('max', axis=1).groupby('Source', sort=False)
        i = 1
        for _, source_results in hp_by_source_sorted:
            source_results.sort_values('Target').plot(x='Target', y=column, rot=270, ax=ax)
            if i >= n_sources_to_display:
                break
            i += 1
        ax.legend(list(hp_by_source_sorted.groups.keys()))

        if show:
            plt.show()

        if output_file_name is not None:
            plt.savefig('%s/%s' % (self.output_dir, output_file_name))

    ## Get the pairwise scores from the simulation and add rank information
    def get_pairwise_scores_with_ranks(self):
        pairwise_scores = self.simulation.results.get_scores().sort_values('Score_XP', ascending=False)

        pairwise_scores['Rank_XP'] = pairwise_scores.reset_index().index
        pairwise_scores = pairwise_scores.sort_values('Score_PX', ascending=False)
        pairwise_scores['Rank_PX'] = pairwise_scores.reset_index().index

        return pairwise_scores

    ## @}
    ## \name Gene Radar Scatter Plot
    ## @{

    ## Generate a gene score radar for a given gene
    def generate_gene_score_radar(self, gene_name: str, output_file_name=None, show=False):
        pairwise_scores = self.simulation.results.get_scores_by_gene_and_protein()

        max_score = pairwise_scores[['XP (logscale)', 'PX (logscale)']].max(axis=1).max()
        min_score = pairwise_scores[['XP (logscale)', 'PX (logscale)']].min(axis=1).min()

        norm = colors.Normalize(vmin=min_score, vmax=max_score)
        cmap = cm.get_cmap('Reds')

        gene_scores_sorted = pairwise_scores.loc[pairwise_scores['Source (Gene)'] == gene_name].sort_values(by='XP (logscale)', ascending=False)
        gene_radar = Genetrank_gene_radar(gene_name, gene_scores_sorted[['Target (Gene)', 'XP (logscale)', 'PX (logscale)']].set_index('Target (Gene)'), norm, cmap)

        if show:
            gene_radar.show()

        if output_file_name is not None:
            gene_radar.save('%s/%s.pdf' % (self.output_dir, output_file_name))

    ## Generate a gene score radar scatter plot
    def generate_gene_score_radar_scatter_plot(self, logFC_logCPM_file: str, genes_to_save: [str]=None):
        pairwise_scores = self.simulation.results.get_scores_by_gene_and_protein()
        pairwise_scores.replace([np.inf, -np.inf], np.nan)
        pairwise_scores.dropna(inplace=True)

        logFC_logCPM_df = pd.read_csv(logFC_logCPM_file, sep='\t').set_index('Gene')

        pairwise_scores_log = pairwise_scores[['Source (Gene)', 'Target (Gene)', 'XP (logscale)', 'PX (logscale)']].sort_values(by='XP (logscale)', ascending=False)
        pairwise_scores_log.columns = ['Source', 'Target', 'XP (logscale)', 'PX (logscale)']
        gene_radar_scatter_plot = Genetrank_gene_radar_scatter_plot(dimensions=(125, 100), logFC_logCPM_df=logFC_logCPM_df, pairwise_results_df=pairwise_scores_log, cmap=cm.get_cmap('Reds'), genes_to_save=genes_to_save, individual_file_name_format=self.output_dir + '/%s_score_radar.pdf')
        gene_radar_scatter_plot.save('%s/score_radar_scatter.pdf'%self.output_dir)
        gene_radar_scatter_plot.close()
    
    ## Generate a gene ratio radar scatter plot
    def generate_gene_ratio_radar_scatter_plot(self, logFC_logCPM_file: str, genes_to_save: [str]=None):
        pairwise_scores = self.simulation.results.get_scores_by_gene_and_protein()
        pairwise_scores.replace([np.inf, -np.inf], np.nan)
        pairwise_scores.dropna(inplace=True)

        logFC_logCPM_df = pd.read_csv(logFC_logCPM_file, sep='\t').set_index('Gene')

        pairwise_ratios_log = pairwise_scores[['Source (Gene)', 'Target (Gene)', 'Ratio XP PX (logscale)', 'Ratio PX XP (logscale)']].sort_values(by='Ratio XP PX (logscale)', ascending=False)
        pairwise_ratios_log.columns = ['Source', 'Target', 'XP (logscale)', 'PX (logscale)']
        gene_radar_scatter_plot = Genetrank_gene_radar_scatter_plot(dimensions=(125, 100), logFC_logCPM_df=logFC_logCPM_df, pairwise_results_df=pairwise_ratios_log, cmap=cm.get_cmap('Blues'), radar_y_range=(0, 1), genes_to_save=genes_to_save, individual_file_name_format=self.output_dir + '/%s_ratio_radar.pdf')
        gene_radar_scatter_plot.save('%s/ratio_radar_scatter.pdf'%self.output_dir)
        gene_radar_scatter_plot.close()

    ## @}
    ## \name Vector Visualizations
    ## @{

    ## Curves for each source where each point represents the probability associated with hitting a given target (x = targets, y = probability) for one direction
    def generate_hit_probability_curves_for_direction(self, direction: str, n_sources_to_display=None, output_file_name=None, show=False):
        assert direction in ['XP', 'PX'], 'Invalid direction %s' % direction

        hit_probabilities = self.simulation.results.get_hit_probabilities_for_direction(direction)

        self.plot_column_by_source(
            hit_probabilities,
            'Hit Probability',
            n_sources_to_display=n_sources_to_display,
            show=show,
            output_file_name=output_file_name)

    ## Curves for each source where each point represents the probability associated with hitting a given target (x = targets, y = probability) for both directions
    def generate_hit_probability_curves(self, n_sources_to_display=None, output_file_name=None, show=False):
        self.generate_hit_probability_curves_for_direction(
            'XP',
            n_sources_to_display=n_sources_to_display,
            output_file_name='XP-%s'%output_file_name,
            show=show)
        self.generate_hit_probability_curves_for_direction(
            'PX',
            n_sources_to_display=n_sources_to_display,
            output_file_name='PX-%s'%output_file_name,
            show=show)

    ## Curves for each source where each point represents the score associated with a given target (x = targets, y = score) for one direction
    def generate_score_curves_for_direction(self, direction: str, n_sources_to_display=None, output_file_name=None, show=False):
        assert direction in ['XP', 'PX'], 'Invalid direction %s' % direction

        scores = self.simulation.results.get_scores_for_direction(direction)

        self.plot_column_by_source(
            scores,
            'Score',
            n_sources_to_display=n_sources_to_display,
            show=show,
            output_file_name=output_file_name)

    ## Curves for each source where each point represents the score associated with a given target (x = targets, y = score) for both directions
    def generate_score_curves(self, n_sources_to_display=None, output_file_name=None, show=False):
        self.generate_score_curves_for_direction(
            'XP',
            n_sources_to_display=n_sources_to_display,
            output_file_name='XP-%s'%output_file_name,
            show=show)
        self.generate_score_curves_for_direction(
            'PX',
            n_sources_to_display=n_sources_to_display,
            output_file_name='PX-%s'%output_file_name,
            show=show)

    ## @}
    ## \name Histograms
    ## @{

    ## Histogram of score distributions for one direction
    def generate_score_distribution_histogram_for_direction(self, direction: str, bins=10, show=False, output_file_name=None, logscale=False):
        assert direction in ['XP', 'PX'], 'Invalid direction %s' % direction

        plt.clf()

        scores = self.simulation.results.get_scores_for_direction(direction)

        if not logscale:
            scores['Score'].hist(bins=bins)
        else:
            scores['Score (logscale)'] = np.log(scores['Score'])
            scores['Score (logscale)'].hist(bins=bins)

        if show:
            plt.show()

        if output_file_name is not None:
            plt.savefig('%s/%s' % (self.output_dir, output_file_name))

    ## Histograms of score distributions for both directions
    def generate_score_distribution_histogram(self, output_file_name=None, bins=10, show=False, logscale=False):
        self.generate_score_distribution_histogram_for_direction(
            'XP',
            bins=bins,
            output_file_name='XP-%s'%output_file_name if output_file_name is not None else None,
            show=show,
            logscale=logscale)
        self.generate_score_distribution_histogram_for_direction(
            'PX',
            bins=bins,
            output_file_name='PX-%s'%output_file_name if output_file_name is not None else None,
            show=show,
            logscale=logscale)

    ## Histogram of difference between scores of pairs in the two directions
    def generate_score_diff_histogram(self, output_file_name=None, show=False):
        plt.clf()

        pairwise_scores = self.simulation.results.get_scores()

        pairwise_scores['Score Diff.'] = pairwise_scores['Score_XP'] - pairwise_scores['Score_PX']

        pairwise_scores['Score Diff.'].hist()

        if show:
            plt.show()

        if output_file_name is not None:
            plt.savefig('%s/%s' % (self.output_dir, output_file_name))

    ## Histogram of difference between ranks of pairs in the two directions
    def generate_xp_px_rank_diff_histogram(self, output_file_name=None, show=False):
        plt.clf()

        pairwise_scores = self.get_pairwise_scores_with_ranks()
        pairwise_scores['Rank Diff'] = pairwise_scores['Rank_XP'] - pairwise_scores['Rank_PX']

        pairwise_scores['Rank Diff'].hist()

        if show:
            plt.show()

        if output_file_name is not None:
            plt.savefig('%s/%s' % (self.output_dir, output_file_name))

    ## @}
    ## \name Scatter Plots
    ## @{

    ## Scatter plot of Ranks x = XP, y = PX, color given by Score in the given direction
    def generate_xp_px_rank_score_scatter_for_direction(self, direction: str, output_file_name=None, show=False, logscale=False):
        plt.clf()

        pairwise_scores = self.get_pairwise_scores_with_ranks()

        if logscale:
            pairwise_scores['Score_%s'%direction] = np.log(pairwise_scores['Score_%s'%direction])

        pairwise_scores.plot(x='Rank_XP', y='Rank_PX', c='Score_%s'%direction, kind='scatter', colormap='Reds')

        if show:
            plt.show()

        if output_file_name is not None:
            plt.savefig('%s/%s' % (self.output_dir, output_file_name))

    ## Scatter plot of x = Rank_XP - Rank_PX, y = Score_XP - Score_PX, color given by Rank in the given direction
    def generate_xp_px_rank_diff_score_diff_scatter_for_direction(self, direction: str, output_file_name=None, show=False):
        plt.clf()

        pairwise_scores = self.get_pairwise_scores_with_ranks()

        pairwise_scores['Rank Diff'] = pairwise_scores['Rank_XP'] - pairwise_scores['Rank_PX']
        pairwise_scores['Score Diff'] = pairwise_scores['Score_XP'] - pairwise_scores['Score_PX']

        pairwise_scores.plot(x='Rank Diff', y='Score Diff', c='Rank_%s'%direction, kind='scatter', colormap='Reds')

        if show:
            plt.show()

        if output_file_name is not None:
            plt.savefig('%s/%s' % (self.output_dir, output_file_name))

    ## @}

##\sbl_add_package_main_class{Genetrank,SBL::SBL_PPIN_simulation_statistics::PPIN_simulation_statistics,
##                            Run statistics for a single simulation,
##                            Raw statistical evaluations of a given simulation
##}
class Genetrank_simulation_statistics:

    ## \name Constructions
    ## @{

    ## Default Constructor
    def __init__(self, simulation: Genetrank_simulation):
        self.simulation = simulation

    ## @}
    ## \name XP Domination
    ## @{

    ## Get the proportion of pairs for which the score in the direction XP is greater than that in the other direction.
    def proportion_xp_dominates(self):
        # Here we take only the pairs that are present in both directions
        pairwise_scores = self.simulation.results.get_scores().dropna()
        pairwise_scores['XP_dominates'] = pairwise_scores['Score_XP'] > pairwise_scores['Score_PX']
        return pairwise_scores['XP_dominates'].mean()

    ## Get the proportion of sources for which all pairs are dominated by the XP direction.
    def proportion_xp_dominates_all(self):
        pairwise_scores = self.simulation.results.get_scores().dropna()
        pairwise_scores['XP_dominates'] = pairwise_scores['Score_XP'] > pairwise_scores['Score_PX']
        total_count = 0
        xp_dominates_all_count = 0
        px_dominates_all_count = 0
        for _, group in pairwise_scores.groupby('Source'):
            if group['XP_dominates'].all():
                xp_dominates_all_count += 1
            elif not group['XP_dominates'].any():
                px_dominates_all_count += 1
            total_count += 1
        
        return (float(xp_dominates_all_count) / total_count, float(px_dominates_all_count) / total_count)
    
    ## @}
    ## \name Saturarion
    ## @{

    ## Get the k top pairs by Ratio PX XP
    def get_k_top_pairs(self, k: int):
        pairwise_results = self.simulation.results.get_scores_by_gene_and_protein()
        pairwise_results.sort_values(by='Ratio PX XP (logscale)', ascending=False, inplace=True)
        pairwise_results['Gene Pair'] = list(zip(pairwise_results['Source (Gene)'], pairwise_results['Target (Gene)']))
        return pairwise_results.head(k)['Gene Pair'].to_list()
    
    ## @}

##\sbl_add_package_main_class{Genetrank,SBL::SBL_PPIN_simulation_statistics::PPIN_multiple_simulation_statistics,
##                            Raw statistics for a set of simulations,
##                            Raw statistic evaluations for a set of simulations
##}
class Genetrank_multiple_simulations_statistics:

    ## \name Constructions
    ## @{

    ## Default Constructor
    def __init__(self, simulations: [Genetrank_simulation]):
        self.simulations_statistics = [Genetrank_simulation_statistics(simulation) for simulation in simulations]

    ## @}
    ## \name Internal Methods
    ## @{

    ## Get the list of restart probabilities for the simulations being evaluated.
    def get_restart_probabilities(self):
        restart_probabilities = []
        for simulation_statistic in self.simulations_statistics:
            restart_probabilities.append(simulation_statistic.simulation.simulation_input.restart_probability)
        return restart_probabilities

    ## @}
    ## \name XP Dominates
    ## @{

    ## For each simulation, get the proportion of pairs for which the score in direction XP is greater than that in the other direction.
    def proportions_xp_dominates(self):
        return [simulation_statistics.proportion_xp_dominates for simulation_statistics in self.simulations_statistics]

    def proportion_xp_dominates_p_values(self, other):
        # This compares this aggregate of multiple simulations statistics with
        # another aggregate of multiple simulations statistics (also PPIN_multiple_simulations_statistics)
        return mannwhitneyu(self.proportions_xp_dominates(), other.proportions_xp_dominates(), alternative='two-sided')
    
    ## @}
    ## \name Saturation
    ## @{

    ## Get union of the k top pairs for all simulations that have r <= r0.
    def k_top_pairs_for_r_up_to(self, k: int, r0: float):
        top_pairs = set()
        for simulation_statistics in self.simulations_statistics:
            restart_probability = simulation_statistics.simulation.simulation_input.restart_probability
            if restart_probability <= r0:
                tp = simulation_statistics.get_k_top_pairs(k)
                #print(tp)
                top_pairs.update(tp)
        
        return top_pairs

    ## @}
