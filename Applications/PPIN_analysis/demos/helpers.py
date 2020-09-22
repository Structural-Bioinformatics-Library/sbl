import os

import pandas as pd
import matplotlib.pyplot as plt

##
# @brief Function to generate a unified file with the scores
#        in ST and TS modes.
#
# @param ppin_file_name The name of the file containing the PPIN
#                       used in the experiments.
# @param targets_file_name The name of the file containing the
#                          targets in the experiments.
# @param R The set of values used for R for which to generate the
#          unified files.
#
# @return No return, a file called 'unified_scores.txt' will be created
#         at the directory for each value r for each experiment.
def unify_st_ts_scores(ppin_file_name, targets_file_name, R, base_dir='./'):
    ex_dirs = [d for d in os.listdir(base_dir) if os.path.isdir(base_dir + '/' + d)]

    for d in ex_dirs:
        for r in R:
            print(d, r)
            try:
                st_scores = pd.read_csv(
                        '%s/%s/r%.2f/%s_%s_%s_r%.2f/hit-scores-all-sorted.txt' % (base_dir, d, r, ppin_file_name, d, targets_file_name,r), 
                        sep='\t', 
                        names=['Source', 'Target', 'Score'])
                ts_scores = pd.read_csv(
                        '%s/%s/r%.2f/%s_%s_%s_r%.2f/hit-scores-all-sorted.txt' % (base_dir, d, r, ppin_file_name, targets_file_name, d,r), 
                        sep='\t', 
                        names=['Target', 'Source', 'Score'])
                unified_scores = st_scores.merge(
                        ts_scores, 
                        on=['Source', 'Target'], 
                        how='inner', 
                        suffixes=('_ST', '_TS'))
                unified_scores.to_csv(
                        '%s/%s/r%.2f/unified_scores.txt' % (base_dir, d, r), 
                        sep='\t',
                        index=False)
            except:
                # Either the execution of the
                # experiment for the current directory
                # is not done or it isn't a directory
                # for an experiment. Either case, just
                continue

##
# @brief Get the proportion of pairs (s, t) for which the score
#        in the direction ST is bigger than in the direction TS
#
# @param ex_dir The directory for the experiment to get the
#               proportion for.
# @param r The r value to get the proportion for.
# @param base_dir The directory where all the experiment directories
#                 are located.
#
# @return A float [0, 1] representing the percentage of pairs (s,t)
#         for which the Score_ST > Score_TS
def get_proportion_st_dominates(ex_dir, r, base_dir='./'):
    df = pd.read_csv(
            '%s/%s/r%.2f/unified_scores.txt' % (base_dir, ex_dir, r),
            sep='\t')
    df['ST_Dominates'] = df['Score_ST'] > df['Score_TS']
    return df['ST_Dominates'].mean()

##
# @brief Get the proportions of ST Dominates of all experiments
#        for a given value of r.
#
# @param r The value of r to be used.
# @param base_dir The directory where all the experiment directories
#                 are located.
#
# @return A list of floats [0, 1] representing the proportions for
#         each experiment.
def get_proportions_st_dominates(r, base_dir='./'):
    ex_dirs = [d for d in os.listdir(base_dir) if os.path.isdir(base_dir + '/' + d)]
    
    proportions = []
    for d in ex_dirs:
        try:
            proportions.append(get_proportion_st_dominates(d, r))
        except:
            continue

    return proportions

def proportions_histograms(r, base_dir=['./'], bins=10, show=False, output_file_name=None):
    for d in base_dirs:
        proportions = get_proportions_st_dominates(r, d)
        plt.hist(proportions, bins=10)

    if show or output_file_name is None:
        # If explicitly asked to show
        # or if there is no filename to
        # write to.
        plt.show()
    if output_file_name is not None:
        plt.savefig(output_file_name)

unify_st_ts_scores('MINT-ppin-human-july-2019-weighted-acyclic', 'proteins-targets-apoptosis-103-entries', [0.01, 0.3])
proportions_01 = get_proportions_st_dominates(0.01)
proportions_30 = get_proportions_st_dominates(0.3)

with open("proportions_01.txt", "w") as proportions_01_file:
    for p in proportions_01:
        proportions_01_file.write("%f\n"%p)

with open("proportions_30.txt", "w") as proportions_30_file:
    for p in proportions_30:
        proportions_30_file.write("%f\n"%p)
