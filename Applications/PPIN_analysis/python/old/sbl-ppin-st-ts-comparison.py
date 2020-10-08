import os
import statistics
import scipy.stats
import numpy as np
import matplotlib.pyplot as plt
from optparse import OptionParser


parser = OptionParser()

parser.add_option("-i", "--idir", dest="idir", metavar="FILE", help="Input directory")
parser.add_option("-s", "--show", action="store_true", dest="show", default=False,  help="Show plots")
parser.add_option("-t", "--toy-symmetry", action="store_true", dest="toy_symmetry", default=False,  help="Test the symmetry on the toy graph: check difference between (s_i, t_j)x(t_i, s_j) rather than (s_i, t_j)x(t_j, s_i)")

(options, args) = parser.parse_args()

hit_scores = []

for root, dirs, _ in os.walk(options.idir):
    for i, d in enumerate(dirs):
        hit_scores.append({})
        with open(os.path.realpath(root + '/' + d + '/hit-scores-all-sorted.txt')) as f:
            for rank, line in enumerate(f):
                line = line.split('\t')
                if not options.toy_symmetry: hit_scores[i][(line[0], line[1])] = (rank, float(line[2]))
                else: hit_scores[i][(line[0].split('_')[1], line[1].split('_')[1])] = (rank, float(line[2]))

hit_scores_unified = {}

unmatched_pairs = []

for source_target, rank_score in hit_scores[0].items():
    source, target = source_target
    rank_st, score_st = rank_score

    rank_ts = None
    score_ts = None

    hit_scores_unified[(source, target)] = (rank_st, score_st, rank_ts, score_ts)

for target_source, rank_score in hit_scores[1].items():
    target, source = target_source
    if options.toy_symmetry: source, target = (target, source)
    rank_ts, score_ts = rank_score

    rank_st = None
    score_st = None

    try:
        rank_st, score_st, _, _ = hit_scores_unified[(source, target)]
    except KeyError:
        pass

    hit_scores_unified[(source, target)] = (rank_st, score_st, rank_ts, score_ts)

rank_diffs = []
score_diffs = []

rank_diffs_by_1000 = [[] for _ in range(8)]
rank_diffs_by_100 = [[] for _ in range(80)]

for source_target, ranks_scores in hit_scores_unified.items():
    rank_st, score_st, rank_ts, score_ts = ranks_scores
    
    if rank_st is not None and rank_ts is not None:
        rank_diffs_by_100[rank_st//100].append((rank_st - rank_ts))
        rank_diffs_by_1000[rank_st//1000].append((rank_st - rank_ts))
        score_diffs.append((score_st - score_ts))

        rank_diffs.append((rank_st - rank_ts))
        score_diffs.append((score_st - score_ts))

        #if (rank_diffs[-1] > 5000):
            #print(score_diffs[-1])
            #print(score_st, score_ts)
        #print(abs(rank_st - rank_ts), abs(score_st - score_ts))
    else:
        unmatched_pairs.append(source_target)

unmatched_st_count = 0
unmatched_ts_count = 0
for pair in unmatched_pairs:
    rank_st, _, _, _ = hit_scores_unified[pair]
    if rank_st is None:
        unmatched_ts_count += 1
    else:
        unmatched_st_count += 1

#print(min(rank_diffs), max(rank_diffs))

print('Total pairs scored:', len(hit_scores_unified))
#print('Total unmatched pairs:', len(unmatched_pairs))
#print('Unmatched pairs per list:', unmatched_st_count, unmatched_ts_count)
#print('Rank Differences mean:', statistics.mean(rank_diffs), 'std dev:', statistics.stdev(rank_diffs))
#print('Scores Differences mean:', statistics.mean(score_diffs), 'std dev:', statistics.stdev(score_diffs))

print('Max rank diff:', max(rank_diffs))
plt.hist(rank_diffs, bins=20)
plt.title('Rank differences')
plt.savefig(options.idir + '/rank_diffs.pdf')
if options.show: plt.show()

plt.clf()

print('Max score diff:', max(score_diffs))
plt.hist(score_diffs, bins=[0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1, 1.1, 1.2, 1.3, 1.4, 1.5, 1.6, 1.7, 1.8, 1.9, 2])
plt.title('Score diffs')
plt.savefig(options.idir + '/score_diffs.pdf')
if options.show: plt.show()

plt.clf()

plt.boxplot(rank_diffs_by_100[:10])
plt.title('Rank differences through rank groups (groups of 100)')
plt.xlabel('100 ranks range index')
plt.savefig(options.idir + '/ranks_diffs_box_and_whiskers_100.pdf')
if options.show: plt.show()

plt.clf()

plt.boxplot(rank_diffs_by_1000)
plt.title('Rank differences through rank groups (groups of 1000)')
plt.xlabel('100 ranks range index')
plt.savefig(options.idir + '/ranks_diffs_box_and_whiskers_1000.pdf')
if options.show: plt.show()

#print(len(hit_scores_unified), unmatched_pair_count, unmatching_rank_count, unmatching_score_count)
