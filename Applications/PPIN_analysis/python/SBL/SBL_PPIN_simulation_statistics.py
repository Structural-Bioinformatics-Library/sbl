import os
import math
import numpy as np
import matplotlib.cm as cm
import matplotlib.colors as colors
import matplotlib.colors
import matplotlib.pyplot as plt

from SBL_PPIN_gene_radar_scatter_plot import *

class PPIN_simulation_visualizations:
    def __init__(self, simulation):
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
    
    def generate_gene_score_radar(self, gene_name, show=False):
        pairwise_scores = self.simulation.results.get_scores_by_gene_and_protein()
        
        max_score = pairwise_scores[['XP (logscale)', 'PX (logscale)']].max(axis=1).max()
        min_score = pairwise_scores[['XP (logscale)', 'PX (logscale)']].min(axis=1).min()

        norm = colors.Normalize(vmin=min_score, vmax=max_score)
        cmap = cm.get_cmap('Reds')

        gene_scores_sorted = pairwise_scores.loc[pairwise_scores['Source (Gene)'] == gene_name].sort_values(by='XP (logscale)', ascending=False)
        gene_radar = PPIN_gene_radar(gene_name, gene_scores_sorted[['Target (Gene)', 'XP (logscale)', 'PX (logscale)']].set_index('Target (Gene)'), norm, cmap)
        if show:
            gene_radar.show()
        gene_radar.save('%s/%s-score_radar.pdf' % (self.output_dir, gene_name))
    
    def generate_gene_score_radar_scatter_plot(self, logFC_logCPM_file):
        pairwise_scores = self.simulation.results.get_scores_by_gene_and_protein()
        logFC_logCPM_df = pd.read_csv(logFC_logCPM_file).set_index('Gene')

        pairwise_scores_log = pairwise_scores[['Source (Gene)', 'Target (Gene)', 'XP (logscale)', 'PX (logscale)']].sort_values(by='XP (logscale)', ascending=False)
        pairwise_scores_log.columns = ['Source', 'Target', 'XP (logscale)', 'PX (logscale)']
        gene_radar_scatter_plot = PPIN_gene_radar_scatter_plot(dimensions=(250, 200), logFC_logCPM_df=logFC_logCPM_df, pairwise_results_df=pairwise_scores_log, cmap=cm.get_cmap('Reds'))
        gene_radar_scatter_plot.save('%s/score_radar_scatter.pdf'%self.output_dir)

    def plot_column_by_source(self, df, column, n_sources_to_display=None, show=False, output_file_name=None):
        plt.clf()

        targets = df['Target'].unique()
        if n_sources_to_display is None: n_sources_to_display = len(df['Source'].unique())

        ax = plt.subplot2grid((1, 1), (0, 0))

        colors = cm.rainbow(np.linspace(0, 1, n_sources_to_display))

        df['max'] = df.groupby('Source')[column].transform('max')
        hp_by_source_sorted = df.sort_values('max', ascending=False).drop('max', axis=1).groupby('Source', sort=False)
        i = 1
        for source, source_results in hp_by_source_sorted:
            source_results.sort_values('Target').plot(x='Target', y=column, rot=270, ax=ax)
            if i >= n_sources_to_display:
                break
            i += 1
        ax.legend(list(hp_by_source_sorted.groups.keys()))

        if show:
            plt.show()

        if output_file_name is not None:
            plt.savefig('%s/%s' % (self.output_dir, output_file_name))

    def generate_hit_probability_curves_for_direction(self, direction, n_sources_to_display=None, output_file_name=None, show=False):
        assert direction in ['XP', 'PX'], 'Invalid direction %s' % direction

        hit_probabilities = self.simulation.results.get_hit_probabilities_for_direction(direction)

        self.plot_column_by_source(
            hit_probabilities,
            'Hit Probability',
            n_sources_to_display=n_sources_to_display,
            show=show,
            output_file_name=output_file_name)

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

    def generate_score_curves_for_direction(self, direction, n_sources_to_display=None, output_file_name=None, show=False):
        assert direction in ['XP', 'PX'], 'Invalid direction %s' % direction

        scores = self.simulation.results.get_scores_for_direction(direction)
        
        self.plot_column_by_source(
            scores,
            'Score',
            n_sources_to_display=n_sources_to_display,
            show=show,
            output_file_name=output_file_name)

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

    def generate_score_distribution_histogram_for_direction(self, direction, show=False, output_file_name=None, logscale=False):
        assert direction in ['XP', 'PX'], 'Invalid direction %s' % direction

        scores = self.simulation.results.get_scores_for_direction(direction)

        if not logscale:
            scores['Score'].hist()
        else:
            scores['Score (logscale)'] = np.log(scores['Score'])
            scores['Score (logscale)'].hist()

        if show:
            plt.show()

        if output_file_name is not None:
            plt.savefig('%s/%s' % (self.output_dir, output_file_name))

    def generate_score_distribution_histogram(self, output_file_name=None, show=False, logscale=False):
        self.generate_score_distribution_histogram_for_direction(
            'XP',
            output_file_name='XP-%s'%output_file_name if output_file_name is not None else None,
            show=show,
            logscale=logscale)
        self.generate_score_distribution_histogram_for_direction(
            'PX',
            output_file_name='PX-%s'%output_file_name if output_file_name is not None else None,
            show=show,
            logscale=logscale)

    def generate_xp_px_rank_diff_histogram(self, output_file_name=None, show=False):
        pairwise_scores = self.simulation.results.get_scores().sort_values('Score_XP', ascending=False)

        pairwise_scores['Rank_XP'] = pairwise_scores.reset_index().index
        pairwise_scores = pairwise_scores.sort_values('Score_PX', ascending=False)
        pairwise_scores['Rank_PX'] = pairwise_scores.reset_index().index

        pairwise_scores['Rank Diff'] = pairwise_scores['Rank_XP'] - pairwise_scores['Rank_PX']

        pairwise_scores['Rank Diff'].hist()

        if show:
            plt.show()
        
        if output_file_name is not None:
            plt.savefig('%s/%s' % (self.output_dir, output_file_name))

#i########################################################################
##\sbl_add_package_main_class{SBL_PPIN_analysis, SBL::PPIN_st_statistics ,
##  Class to compute stats and perform plots from the output of a claculation
## }
#i########################################################################
class PPIN_experiment_statistics:
    def __init__(self, rootdir, graph_name, sources_name, targets_name, logscale, show, figure_format='pdf'):
        self.rootdir = rootdir
        self.logscale = logscale
        self.show = show

        self.figure_format = figure_format

        # Load all the results
        self.st_results = []
        self.ts_results = []
        for dir in os.listdir(self.rootdir):
            if dir[0] != 'r': continue
            try:
                self.st_results.append(PPIN_st_statistics('%s/%s/%s_%s_%s_%s' % (self.rootdir, dir, graph_name, sources_name, targets_name, dir), '.', False, False))
            except OSError:
                pass

            try:
                self.ts_results.append(PPIN_st_statistics('%s/%s/%s_%s_%s_%s' % (self.rootdir, dir, graph_name, targets_name, sources_name, dir), '.', False, False))
            except OSError:
                pass

        # Order results by r
        self.st_results.sort(key=lambda result: result.idir[-5:])
        self.ts_results.sort(key=lambda result: result.idir[-5:])

    def r_variation_exploration(self, mode):
        results = []
        if mode == 'ST':
            results = self.st_results
        else:
            results = self.ts_results

        sources = list(set(results[0].m_d_src))

        # S, D, and Delta are as defined in the accompanying paper
        S = []      # S is the scores vector per source and per restart rate
        D = []      # D is the difference of the score vector for each step in restart rate
        Delta = []  # Delta is the vector of differences between the best score of a pair across values of ar, and the worst

        for source in sources:
            S_s = []
            D_s = []

            for result in results:
                source_indexes = np.where(result.m_d_src == source)[0]

                score_vector = result.m_d_val_norm[int(source_indexes[0]):int(source_indexes[-1])+1]
                S_s.append(score_vector)

                if len(S_s) > 1:
                    D_s.append(np.sum(np.absolute(np.subtract(score_vector, S_s[-2]))))

            S.append(S_s)
            D.append(D_s)

            Delta_s = [max(S_r) - min(S_r) for S_r in np.array(S_s).transpose()]
            # By transposing S_s we have a matrix where each row represents the score of the current source towards a specific target accross the different values of r
            # That is, if R = {0.01, 0.2, 0.3} then S_r = [S_0.01(s, t), S_0.2(s, t), S_0.3(s, t)]
            Delta.append(Delta_s)

        D = np.array(D)
        Delta = np.array(Delta)
        
        ind = np.arange(len(sources))
        width = 0.8

        plt.title('Distribution of stability for pairs')
        plt.hist([x if x <= 5 else 5 for x in Delta.flatten()])
        if self.show:
            plt.show()
        else:
            plt.savefig(self.rootdir + '/figures/stability_for_pairs_considering_r_' + mode + '.' + self.figure_format)

        plt.clf()

        plt.title('Stability of scores on a pers source basis as a function of the restart rate')
        plt.xticks(ind, list(map(lambda x: results[0].m_dico_index_to_name[x], sources)), rotation=270, fontsize=5)

        for result, D_r in zip(results, D.transpose()):
            plt.bar(ind, D_r, width, label=result.idir[-5:])
        plt.legend()

        if len(D) > 100:
            # Make the plot widerso all labels can be read
            plt.gca().margins(x=0)
            plt.gcf().canvas.draw()
            tl = plt.gca().get_xticklabels()
            maxsize = max([t.get_window_extent(renderer=plt.gcf().canvas.get_renderer()).width for t in tl])
            m = 0.1
            s = maxsize/plt.gcf().dpi * len(sources) + 2*m
            margin = m/plt.gcf().get_size_inches()[0]
            plt.gcf().subplots_adjust(left=margin, right=1.-margin)
            plt.gcf().set_size_inches(s, plt.gcf().get_size_inches()[1])

        if self.show:
            plt.show()
        else:
            plt.savefig(self.rootdir + '/figures/stability_per_score_considering_r_' + mode + '.' + self.figure_format)
        plt.clf()

    def st_ts_rank_diffs_by_groups(self, rankings, group_size, restart_proba):
        rank_diffs = [[] for _ in range(len(rankings[0]) // group_size + 1)]

        for pair in rankings[0]:
            if pair in rankings[1]:
                rank_diffs[rankings[0][pair][0] // group_size].append(rankings[0][pair][0] - rankings[1][pair][0])
        plt.title('Rank differences through rank groups (groups of %d)' % group_size)
        plt.xlabel('Rank Slices')
        if len(rank_diffs) > 20:
            rank_diffs_to_plot = [rank_diffs for i, rank_diffs in enumerate(rank_diffs) if i % (len(rank_diffs) // 20) == 0]
            plt.boxplot(rank_diffs_to_plot)
            plt.xticks(np.arange(len(rank_diffs_to_plot) + 1), ['']  + [str(i*(len(rank_diffs) // 20)*100) + '-' + str(i*(len(rank_diffs) // 20)*100 + 100) for i in range(len(rank_diffs_to_plot))], rotation=270)
        else:
            plt.boxplot(rank_diffs)
            plt.xticks(np.arange(len(rank_diffs) + 1), [''] + [str(i*100) + '-' + str(i*100 + 100) for i in range(len(rank_diffs))], rotation=270)
        if self.show:
            plt.show()
        else:
            plt.savefig(self.st_ts_output_directory(restart_proba) + '/rank_diffs_box_and_whiskers_%d.' % group_size + self.figure_format)
        plt.clf()


    def st_ts_score_diffs(self, rankings, restart_proba):
        score_diffs = []

        for pair in rankings[0]:
            if pair in rankings[1]:
                score_diffs.append((rankings[0][pair][1] - rankings[1][pair][1]) )

        plt.title('Difference of Scores of pairs (s, t) in ST v TS')
        plt.hist(score_diffs, bins=[float(x)/10.0 for x in range(math.floor(min(score_diffs))*10, math.ceil(max(score_diffs))*10, 1)])
        if self.show:
            plt.show()
        else:
            plt.savefig(self.st_ts_output_directory(restart_proba) + '/score_diffs.' + self.figure_format)
        plt.clf()

    def st_ts_rank_scatter(self, rankings, restart_proba):
        st_ranks = [rankings[0][pair][0] for pair in rankings[0] if pair in rankings[1] and rankings[0][pair][1] > 0]
        st_scores = [rankings[0][pair][1] for pair in rankings[0] if pair in rankings[1] and rankings[0][pair][1] > 0]
        ts_ranks = [rankings[1][pair][0] for pair in rankings[0] if pair in rankings[1] and rankings[1][pair][1] > 0]
        ts_scores = [rankings[1][pair][1] for pair in rankings[0] if pair in rankings[1] and rankings[1][pair][1] > 0]

        # pairs ordered by their rank in st
        st_scores, st_ranks, ts_ranks, ts_scores = zip(*sorted(zip(st_scores, st_ranks, ts_ranks, ts_scores), reverse=True))
        st_scores_log = [math.log(score) for score in st_scores]
        colors = cm.rainbow([(score_log - min(st_scores_log))/(max(st_scores_log) - min(st_scores_log)) for score_log in (st_scores_log)])
        plt.title('Ranks in ST and TS (violet to red according to score in ST)')
        plt.xlabel('Rank of pair in ST')
        plt.ylabel('Rank of pair in TS')
        plt.gca().set_aspect('equal')
        plt.scatter(st_ranks, ts_ranks, c=colors, s=1)
        plt.colorbar(cm.ScalarMappable(matplotlib.colors.Normalize(max(st_scores_log), min(st_scores_log)), cm.rainbow))
        if self.show:
            plt.show()
        else:
            plt.savefig(self.st_ts_output_directory(restart_proba) + '/st_ts_rank_scatter_by_st.' + self.figure_format)
        plt.clf()

        # pairs ordered by their rank in ts
        ts_scores, ts_ranks, st_ranks, st_scores = zip(*sorted(zip(ts_scores, ts_ranks, st_ranks, st_scores), reverse=True))
        ts_scores_log = [math.log(score) for score in ts_scores]
        colors = cm.rainbow([(score_log - min(st_scores_log))/(max(st_scores_log) - min(st_scores_log)) for score_log in (ts_scores_log)])
        plt.title('Ranks in ST and TS (violet to red according to score in TS)')
        plt.xlabel('Rank of pair in ST')
        plt.ylabel('Rank of pair in TS')
        plt.gca().set_aspect('equal')
        plt.scatter(st_ranks, ts_ranks, c=colors, s=1)
        plt.colorbar(cm.ScalarMappable(matplotlib.colors.Normalize(max(ts_scores_log), min(ts_scores_log)), cm.rainbow))
        if self.show:
            plt.show()
        else:
            plt.savefig(self.st_ts_output_directory(restart_proba) + '/st_ts_rank_scatter_by_ts.' + self.figure_format)
        plt.clf()

        # pairs ordered by their difference in rank from st to ts
        st_scores, ts_scores, st_ranks, ts_ranks = zip(*sorted(zip(st_scores, ts_scores, st_ranks, ts_ranks), key=lambda x: abs(x[0] - x[1])))
        score_diffs_log = [math.log(abs(st_score-ts_score + 0.00000000001)) for st_score, ts_score in zip(st_scores, ts_scores)]
        colors = cm.rainbow([(score_diff - min(score_diffs_log))/(max(score_diffs_log) - min(score_diffs_log)) for score_diff in score_diffs_log])
        plt.title('Ranks in ST and TS (violet to red according to score difference ST v TS)')
        plt.xlabel('Rank of pair in ST')
        plt.ylabel('Rank of pair in TS')
        plt.gca().set_aspect('equal')
        plt.scatter(st_ranks, ts_ranks, c=colors, s=1)
        plt.colorbar(cm.ScalarMappable(matplotlib.colors.Normalize(max(score_diffs_log), min(score_diffs_log)), cm.rainbow))
        if self.show:
            plt.show()
        else:
            plt.savefig(self.st_ts_output_directory(restart_proba) + '/st_ts_rank_scatter_by_diff.' + self.figure_format)
        plt.clf()

    def st_ts_rank_score_scatter(self, rankings, restart_proba):
        rank_diffs = [(rankings[0][pair][0] - rankings[1][pair][0]) for pair in rankings[0] if pair in rankings[1] and rankings[0][pair][1] > 0]
        score_diffs = [(rankings[0][pair][1] - rankings[1][pair][1]) for pair in rankings[0] if pair in rankings[1] and rankings[0][pair][1] > 0]
        st_ranks = [rankings[0][pair][0] for pair in rankings[0] if pair in rankings[1] and rankings[0][pair][1] > 0]
        ts_ranks = [rankings[1][pair][0] for pair in rankings[0] if pair in rankings[1] and rankings[1][pair][1] > 0]

        colors = cm.rainbow([(st_rank - min(st_ranks))/(max(st_ranks) - min(st_ranks)) for st_rank in st_ranks])
        plt.title('Rank Difference x Score Difference (Colors following rank in ST)')
        plt.xlabel('Difference of Rank')
        plt.ylabel('Difference of Score')
        #plt.gca().set_aspect('equal')
        plt.scatter(rank_diffs, score_diffs, c=colors, s=1)
        if self.show:
            plt.show()
        else:
            plt.savefig(self.st_ts_output_directory(restart_proba) + '/rank_diff_score_diff_scatter_by_st.' + self.figure_format)
        plt.clf()

        colors = cm.rainbow([(ts_rank - min(ts_ranks))/(max(ts_ranks) - min(ts_ranks)) for ts_rank in ts_ranks])
        plt.title('Rank Difference x Score Difference (Colors following rank in TS)')
        plt.xlabel('Difference of Rank')
        plt.ylabel('Difference of Score')
        #plt.gca().set_aspect('equal')
        plt.scatter(rank_diffs, score_diffs, c=colors, s=1)
        if self.show:
            plt.show()
        else:
            plt.savefig(self.st_ts_output_directory(restart_proba) + '/rank_diff_score_diff_scatter_by_ts.' + self.figure_format)
        plt.clf()

    def st_ts_comparison(self):
        for results in zip(self.st_results, self.ts_results):
            rankings = []
            for result in results:
                ranking = {}
                with open(result.idir + '/hit-scores-all-sorted.txt') as ranking_file:
                    for rank, line in enumerate(ranking_file):
                        line = line.split('\t')
                        ranking[frozenset([line[0], line[1]])] = (rank, float(line[2]))

                rankings.append(ranking)
            
            self.st_ts_rank_diffs(rankings, results[0].idir[-5:])
            self.st_ts_score_diffs(rankings, results[0].idir[-5:])
            self.st_ts_rank_diffs_by_groups(rankings, 100, results[0].idir[-5:])
            self.st_ts_rank_diffs_by_groups(rankings, 1000, results[0].idir[-5:])
            self.st_ts_rank_scatter(rankings, results[0].idir[-5:])
            self.st_ts_rank_score_scatter(rankings, results[0].idir[-5:])

            self.make_lists_for_quadrants(rankings, results[0].idir[-5:])
