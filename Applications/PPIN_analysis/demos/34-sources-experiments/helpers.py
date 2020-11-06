import os
import pandas as pd
import matplotlib.pyplot as plt

def create_unified_score_list(ppin_file, sources_file, targets_file, r, base_dir):
    ppin_name = os.path.splitext(ppin_file)[0]
    sources_name = os.path.splitext(sources_file)[0]
    targets_name = os.path.splitext(targets_file)[0]

    results = {}
    sources = set()

    with open('%s/r%.2f/%s_%s_%s_r%.2f/hit-scores-all-sorted.txt' % (base_dir, r, ppin_name, sources_name, targets_name, r)) as ST_scores_file:
        for result in ST_scores_file:
            source, target, score = tuple(result.split())
            sources.add(source)
            results[frozenset([source, target])] = (score, None)

    with open('%s/r%.2f/%s_%s_%s_r%.2f/hit-scores-all-sorted.txt' % (base_dir, r, ppin_name, targets_name, sources_name, r)) as TS_scores_file:
        for result in TS_scores_file:
            source, target, score = tuple(result.split())
            results[frozenset([source, target])] = (results[frozenset([source, target])][0], score)

    with open('%s/r%.2f/hit-scores-st-ts.txt' % (base_dir, r), 'w') as output_file:
        output_file.write('Source\tTarget\tScore ST\tScore TS\n')
        for pair in results:
            source = pair & sources
            target = pair - source
            output_file.write('%s\t%s\t%f\t%f\n' % (list(source)[0], list(target)[0], float(results[pair][0]), float(results[pair][1])))

def gen_unified_score_lists(ppin_file, sources_base, targets_file, R, base_dir='.'):
    ex_dirs = [d for d in os.listdir(base_dir) if os.path.isdir(d)]

    for r in R:
        for d in ex_dirs:
            create_unified_score_list(ppin_file, sources_base + '-' + d, targets_file, r, d)

def st_ts_proportion_hist(base_dir, r):
    df = pd.read_csv('%s/r%.2f/hit-scores-st-ts.txt' % (base_dir, r), sep='\t')
    df['ST Dominates'] = df['Score ST'] > df['Score TS']
    df.groupby('Source')['ST Dominates'].mean().hist()
    plt.show()

def st_ts_mean_proportion_hist(R, base_dir='.'):
    ex_dirs = [d for d in os.listdir(base_dir) if os.path.isdir(d)]

    for r in R:
        sources_things = pd.DataFrame(columns=['Source', 'ST Dominates'])

        for d in ex_dirs:
            df = pd.read_csv('%s/%s/r%.2f/hit-scores-st-ts.txt' % (base_dir, d, r), sep='\t')
            df['ST Dominates'] = df['Score ST'] > df['Score TS']
            tmp = df.groupby('Source')['ST Dominates'].mean().reset_index()
            sources_things = sources_things.append(tmp, ignore_index=True)

        sources_things.groupby('Source').mean().hist()
        print(sources_things['Source'].unique())
        plt.show()
