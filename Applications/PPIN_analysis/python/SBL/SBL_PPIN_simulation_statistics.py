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

    def st_ts_output_directory(self, restart_proba):
        return '%s/figures/%s' % (self.rootdir, restart_proba)

    def st_ts_rank_diffs(self, rankings, restart_proba):
        rank_diffs = []

        for pair in rankings[0]:
            if pair in rankings[1]:
                rank_diffs.append(rankings[0][pair][0] - rankings[1][pair][0])

        plt.title('Difference of pairs (s, t) in ST v TS')
        plt.hist(rank_diffs, bins=20)
        if self.show:
            plt.show()
        else:
            plt.savefig(self.st_ts_output_directory(restart_proba) + '/rank_diffs.' + self.figure_format)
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

    def write_quadrant_list_to_file(self, filename, st_pairs, ts_pairs, rankings, sort_by, restart_proba):
        sources = set([self.st_results[0].m_dico_index_to_name[index] for index in self.st_results[0].m_d_src])

        pairs_in_quadrant = st_pairs & ts_pairs 
        quadrant_list = []
        for pair in pairs_in_quadrant:
            source = list(pair & sources)[0]
            target = list(pair - sources)[0]
            quadrant_list.append((source, target, rankings[0][pair][1], rankings[1][pair][1]))

        if sort_by == 'ST':
            sort_func = lambda x: (x[2], x[3]) # Sort by ST score first, TS score second
        elif sort_by == 'TS':
            sort_func = lambda x: (x[3], x[2]) # Sort by TS score first, ST score second
        else:
            # Exception or something
            pass

        quadrant_list.sort(key=sort_func, reverse=True)

        with open(self.st_ts_output_directory(restart_proba) + '/' + filename, 'w') as output_file:
            for line in quadrant_list:
                output_file.write('%s\t%s\t%f\t%.5f\n'%line)

    def make_lists_for_quadrants(self, rankings, restart_proba, cutoff=500):
        all_st = set(rankings[0].keys())
        all_ts = set(rankings[1].keys())

        small_st = set([pair for pair in rankings[0] if rankings[0][pair][0] < cutoff])
        large_st = all_st - small_st

        small_ts = set([pair for pair in rankings[1] if rankings[1][pair][0] < cutoff])
        large_ts = all_ts - small_ts

        self.write_quadrant_list_to_file('R1_rankings.txt', small_st, small_ts, rankings, 'ST', restart_proba)
        self.write_quadrant_list_to_file('R2_rankings.txt', large_st, small_ts, rankings, 'TS', restart_proba)
        self.write_quadrant_list_to_file('R3_rankings.txt', small_st, large_ts, rankings, 'ST', restart_proba)
        self.write_quadrant_list_to_file('R4_rankings.txt', large_st, large_ts, rankings, 'ST', restart_proba)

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
        
class PPIN_st_statistics:

    def __init__(self, idir, odir, logscale, show, figure_format='pdf', mode=''):
        self.idir = idir
        self.odir = odir
        self.logscale = logscale
        self.show = show
        self.figure_format = figure_format

        self.mode = mode

        self.scatter = False

        # Data structure reused all over the class
        self.m_dico_index_to_name = {}


        ## \name Block: normalization data: one value for each target
        ## @{
        normalization_distribution_filename = self.idir + '/normalization-distribution.txt'
        self.m_n_tar = []  # Identification of targets
        self.m_n_val = []  # Associated probabilities
        self.m_n_tar, self.m_n_val = np.loadtxt(
            normalization_distribution_filename, delimiter='\t', unpack=True)
        self.num_tar = len(self.m_n_tar)  # num of targets
        ## @}

        ## \name Block: hit data ie triples (source, target, proba)
        ## @{
        # Hit data: #s x 3t values, i.e. #s hit vectors
        # hit_vectors_filename = self.idir + '/restart_distribution.txt'
        hit_vectors_filename = self.idir + '/hit-vectors.txt'

        self.m_d_src = []
        self.m_d_tar = []     # source and target
        self.m_d_val = []
        self.m_d_val_norm = []  # value and normalized value

        # Load input file
        self.m_d_src, self.m_d_tar, self.m_d_val = \
            np.loadtxt(hit_vectors_filename, delimiter='\t', unpack=True)

        self.num_src = int(len(self.m_d_src) / self.num_tar)  # number of sources


        ## @}

        # Input:    FILE map_protein_name_protin_index generated by sbl-ppin-gen-Markov-transition-matrix.exe
        # Output:   The m_dico_index_to_name
        # Desc.:    Load the map <protein index, protein name>
        dico_filename = self.idir + '/map_protein_name_idx.txt'
        for line in open(dico_filename, 'r').readlines():
            n, i = line.split()
            self.m_dico_index_to_name[int(i)] = n

        # Creating m_dico_index_to_name for each target's normalization
        # coefficient
        self.m_n_map = {}
        for i in range(len(self.m_n_tar)):
            self.m_n_map[self.m_n_tar[i]] = self.m_n_val[i]

        # Normalizing: storing normalized scores into self.m_d_val_norm
        for i in range(len(self.m_d_tar)):
            self.m_d_val_norm.append(
                self.m_d_val[i] / self.m_n_map[self.m_d_tar[i]])

        # The list of sources ordered by their best score
        _, self.sorted_srcs = zip(*sorted(zip(self.m_d_val_norm, self.m_d_src), reverse=True))
        self.sorted_srcs = list(dict.fromkeys(self.sorted_srcs)) # Remove the duplicates without changing order
        # Extracting vectors size i.e. num targets
        # python2 ok, python 3 ko
        # assert self.num_tar == len(filter(lambda x: x == self.m_d_src[0], self.m_d_src))
        #assert self.num_tar == len(list(filter(lambda x: x == self.m_d_src[0], self.m_d_src)))
        #assert self.num_tar == len( [x for x in self.m_d_src if x == self.m_d_src[0] ] )

    # Input:    FILE containing the normalization data
    # Output:   PNG FILE of the normalization curve
    # Desc.:    Plot the rel. centrality curve from the normalized distribution
    def hit_vectors_cumulated_normalization_curve(self):
        fig = plt.figure()
        ax = plt.subplot2grid((1, 1), (0, 0))
        y

    # Input:    FILE containing the hit vectors
    # Output:   PNG FILE of the hit curves
    # Desc.:    Plot the hit curves from the hit vectors
    # dulfer-fcazals> more  ../demos/test2/MINT-ppin-human-july-2019_proteins-sources-example-5-entries_proteins-targets-apoptosis-103-entries_0.30/restart_distribution.txt
    # 700     440     0.01581263
    # 700     576     0.00858305
    # 700     720     0.00908938
    def hit_probability_curves(self, n_sources_to_display=None):
        # Getting the target protein names to label the point in the x-axis
        tar_labels = np.array(
            list(map(lambda x: self.m_dico_index_to_name[x], self.m_d_tar[0:self.num_tar])))

        # Plot the figure
        fig = plt.figure()
        ax = plt.subplot2grid((1, 1), (0, 0))

        if n_sources_to_display is None: n_sources_to_display = self.num_src

        # Get different colors for each line and put on a list
        colors = cm.rainbow(np.linspace(
            0, 1, n_sources_to_display))

        # for i, c in zip(range(len(self.m_d_src)/self.num_tar), colors) :
        for src, c in zip(self.sorted_srcs[:n_sources_to_display], colors):
            src_indexes = np.where(self.m_d_src == src)[0]
            x = self.m_d_val[src_indexes[0]:src_indexes[-1]+1]
            if self.scatter:
                ax.scatter(tar_labels, x, color=c, label=self.m_dico_index_to_name[src])
            else:
                ax.plot(tar_labels, x, color=c, label=self.m_dico_index_to_name[src])

        plt.title('Hit probability')
        plt.legend()
        plt.grid()

        for label in ax.xaxis.get_ticklabels():
            label.set_rotation(270)

        plt.subplots_adjust(bottom=0.2)

        if self.logscale and not self.scatter:
            plt.yscale('log')

        if self.show:
            plt.show()
        else:
            filename = self.odir + '/hit-probability-vectors_' + self.mode + '.' + self.figure_format
            plt.savefig(filename, format=self.figure_format)
            plt.close(fig)

   # Input:    FILE containing the hit vectors, FILE containing the normalization data
    # Output:   PNG FILE of the normalized hit curves
    # Desc.:    Plot the hit curves from the hit vectors and the rel.
    # centrality data
    def hit_score_curves(self, output_filename=None, n_sources_to_display=None):
        # Getting the target protein names to label the point in the x-axis
        tar_labels = np.array(
            list(map(lambda x: self.m_dico_index_to_name[x], self.m_d_tar[0:self.num_tar])))

        # Plotting figure
        fig = plt.figure()
        ax = plt.subplot2grid((1, 1), (0, 0))

        if n_sources_to_display is None: n_sources_to_display = self.num_src

        # Get different colors for each curve
        colors = cm.rainbow(np.linspace(
            0, 1, n_sources_to_display))

        # for i, c in zip(range(len(self.m_d_src)/self.num_tar), colors) :
        for src, c in zip(self.sorted_srcs[:n_sources_to_display], colors):
            src_indexes = np.where(self.m_d_src == src)[0]
            x = self.m_d_val_norm[src_indexes[0]:src_indexes[-1]+1]
            if self.scatter:
                ax.scatter(tar_labels, x, color=c, label=self.m_dico_index_to_name[src])
            else:
                ax.plot(tar_labels, x, color=c, label=self.m_dico_index_to_name[src])

        plt.title('Hit score')
        plt.grid()
        plt.legend()

        for label in ax.xaxis.get_ticklabels():
            label.set_rotation(270)

        plt.subplots_adjust(bottom=0.2)

        if self.logscale and not self.scatter:
            plt.yscale('log')

        if output_filename is None:
            output_filename = self.odir + '/hit-score-vectors_' + self.mode + '.' + self.figure_format

        if self.show:
            plt.show()
        else:
            plt.savefig(output_filename, format=self.figure_format)
            plt.close(fig)

    # Input:    FILE containing the hit vectors, FILE containing the normalization data, MAP protein index to protein name
    # Output:   TXT FILEs of the pairs of proteins (source, target) normalized/unnormalized, PNG FILE hit score ranking
    # Desc.:    Rank the pairs of proteins (source, target) from the hit
    # vectors and the rel. centrality data
    def hit_probabilities_and_scores_all_sorted(self, output_filename=None):
        # Make sure the pairs are sorted by score decreasing
        sorted_scores, sorted_probs, sorted_sources, sorted_targets = zip(*sorted(zip(self.m_d_val_norm, self.m_d_val, self.m_d_src, self.m_d_tar), reverse=True))

        # Writing results to file
        rank_output_filename = self.idir + '/hit-probabilities-all-sorted.txt'
        outf = open(rank_output_filename, 'w')

        for src, tar, prob in zip(sorted_sources, sorted_targets, sorted_probs):
            outf.write('%s\t%s\t%.5f\n' % (self.m_dico_index_to_name[src], self.m_dico_index_to_name[tar], prob))
        outf.close()

        # Writing normalized results to file
        rank_output_filename = self.idir + '/hit-scores-all-sorted.txt'
        outf = open(rank_output_filename, 'w')

        y = []
        for src, tar, score in zip(sorted_sources, sorted_targets, sorted_scores):
            outf.write('%s\t%s\t%.5f\n' % (self.m_dico_index_to_name[src], self.m_dico_index_to_name[tar], score))
            y.append(score)  # Extracting ranked values
        outf.close()

        # Plot normalized ranked scores curve
        fig = plt.figure()
        plt.plot(range(len(y)), y)
        plt.title('All hit scores\n(ranking)')
        plt.grid()

        if self.logscale:
            plt.yscale('log')

        rank_output_filename = self.odir + '/hit-scores-all-sorted_' + self.mode + '.' + self.figure_format

        plt.savefig(rank_output_filename, format=self.figure_format)
        plt.close(fig)

    def hit_scores_histogram(self, logscale=True):
        plt.title('Distribution of Scores')
        if logscale:
            plt.hist([math.log(score, 10) for score in self.m_d_val_norm if score > 0], bins=20)
        else:
            plt.hist(self.m_d_val_norm, bins=20)
        if self.show:
            plt.show()
        else:
            plt.savefig(self.odir + '/distribution_of_scores_' + self.mode + '.' + self.figure_format)
        
        plt.clf()

    def run_stats_plots(self, n_sources_to_display=None, figure_file_suffix=''):
        self.hit_vectors_cumulated_normalization_curve()
        self.hit_probability_curves(n_sources_to_display=n_sources_to_display)
        self.hit_score_curves(n_sources_to_display=n_sources_to_display)
        self.hit_probabilities_and_scores_all_sorted()
        self.hit_scores_histogram()

