import os

import matplotlib.pyplot as plt
from optparse import OptionParser

from SBL import SBL_PPIN_analysis
# from SBL_PPIN_st_statistics import SBL_PPIN_st_statistics sblppinstats
from SBL_PPIN_analysis import *

parser = OptionParser()

parser.add_option("-i", "--idir", dest="idir", metavar="FILE", help="Input directory")
parser.add_option("-o", "--odir", dest="odir", metavar="FILE", help="Output directory")
parser.add_option("-n", "--nsources", dest="nsources", metavar="int", help="Number of sources for which to make the visualization")
parser.add_option("-l", "--logscale", action="store_true", dest="logscale", default=False,  help="Boolean to plot the y-axis in log scale")

parser.add_option("-s", "--show", action="store_true", dest="show", default=False,  help="Show plots")

(options, args) = parser.parse_args()

results = []

for root, dirs, _ in os.walk(options.idir, topdown=False):
    for dir in dirs:
        results.append(PPIN_st_statistics(root+'/'+dir, root+'/'+dir, options.logscale, options.show))

results.sort(key=lambda result: result.idir[-5:])

different_indexes = 0
for i in range(len(results)-1):
    different_indexes += len([k for k in results[i].m_dico_index_to_name if k not in results[i+1].m_dico_index_to_name or results[i+1].m_dico_index_to_name[k] != results[i].m_dico_index_to_name[k]])
print(different_indexes)

if different_indexes > 0:
    print('Protein IDs are not consistent between results')
    # Should produce error

sources = list(set(results[0].m_d_src))
print(len(sources))

S = []
D = []
Delta = []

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
    Delta.append(Delta_s)

D = np.array(D)
Delta = np.array(Delta)

#print(D.transpose())

ind = np.arange(len(sources))
width = 0.8

plt.title('Stability of score on a per source basis, as a function of the restart rate')
plt.xticks(ind, list(map(lambda x: results[0].m_dico_index_to_name[x], sources)), rotation=270)

for result, D_r in zip(results, D.transpose()):
    #print(D_r)
    plt.bar(ind, D_r, width, label=result.idir[-5:])

plt.legend()

if options.show: plt.show()
plt.savefig(options.odir + '/stability_per_score_considering_r.pdf')

plt.clf()

plt.title('Distribution of stability for pairs')
print(max(Delta.flatten()))
plt.hist([x if x <= 5 else 5 for x in Delta.flatten()], bins=int())
if options.show: plt.show()
plt.savefig(options.odir + '/stability_for_pairs.pdf')

plt.clf()

plt.boxplot([Delta.flatten()])
plt.title('Distribution of stability for pairs (delta_R(s, t))')
plt.savefig(options.idir + '/stability_for_pairs_box.pdf')
if options.show: plt.show()
