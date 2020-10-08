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

proj = PPIN_st_statistics(options.idir, options.odir, options.logscale, options.show)

# Get the list of sources sorted by score
_, sorted_src = zip(*sorted(zip(proj.m_d_val_norm, proj.m_d_src), reverse=True))

sorted_src = list(dict.fromkeys(sorted_src))

srcs_indexes = []
srcs_hit_vectors = []
srcs_score_vectors = []

for src in sorted_src[:int(options.nsources)]:
    src_indexes = np.where(proj.m_d_src == src)[0]

    srcs_indexes.append(src_indexes)
    srcs_hit_vectors.append(proj.m_d_val[src_indexes[0]:src_indexes[-1]+1]) # Get the hit probabilities for the source
    srcs_score_vectors.append(proj.m_d_val_norm[src_indexes[0]:src_indexes[-1]+1]) # Get the hit sources for the source

print(srcs_indexes)

tar_labels = np.array(
        list(map(lambda x: proj.m_dico_index_to_name[x], proj.m_d_tar[:proj.num_tar]))
        )

fig = plt.figure()
ax = plt.subplot2grid((1,1), (0,0))

colors = cm.rainbow(np.linspace(0, 1, len(proj.m_d_src)/proj.num_tar))

for i, c in zip(range(int(options.nsources)), colors):
    ax.plot(tar_labels, srcs_hit_vectors[i], label=proj.m_dico_index_to_name[proj.m_d_src[srcs_indexes[i][0]]])

plt.title('Hit probability (best 5 sources)')
plt.legend()
plt.grid()

for label in ax.xaxis.get_ticklabels():
    label.set_rotation(270)

plt.subplots_adjust(bottom=0.2)

if options.logscale:
    plt.yscale('log')

if options.show:
    plt.show()
else:
    filename = proj.odir + '/hit-probability-vectors-best-5'
    plt.savefig(filename, format='pdf')
    plt.close(fig)

fig = plt.figure()
ax = plt.subplot2grid((1,1), (0,0))

for i, c in zip(range(int(options.nsources)), colors):
    ax.plot(tar_labels, srcs_score_vectors[i], label=proj.m_dico_index_to_name[proj.m_d_src[srcs_indexes[i][0]]])

plt.title('Hit scores (best 5 sources)')
plt.legend()
plt.grid()

for label in ax.xaxis.get_ticklabels():
    label.set_rotation(270)

plt.subplots_adjust(bottom=0.2)

if options.logscale:
    plt.yscale('log')

if options.show:
    plt.show()
else:
    filename = proj.odir + '/hit-score-vectors-best-5.pdf'
    plt.savefig(filename, format='pdf')
    plt.close(fig)

for target_name in tar_labels:
    target_index = list(proj.m_dico_index_to_name.keys())[list(proj.m_dico_index_to_name.values()).index(target_name)]
    _, sorted_src_for_target = zip(*sorted(zip([val for tar, val in zip(proj.m_d_tar, proj.m_d_val_norm) if tar == target_index], [src for tar, src in zip(proj.m_d_tar, proj.m_d_src) if tar == target_index]), reverse=True))
    print(sorted_src_for_target[:int(options.nsources)])

    fig = plt.figure()
    ax = plt.subplot2grid((1,1), (0,0))

    for source_index, c in zip(sorted_src_for_target[:int(options.nsources)], colors):
        ax.plot(tar_labels, [score for src_indx, score in zip(proj.m_d_src, proj.m_d_val_norm) if src_indx == source_index], label=proj.m_dico_index_to_name[source_index])

    plt.title('Hit scores (best 5 sources for ' + target_name + ')')
    plt.legend()
    if options.show:
        plt.show()
    else:
        filename = proj.odir + '/hit-score-vectors-best-5-' + target_name + '.pdf'
        plt.savefig(filename, format='pdf')
        plt.close(fig)
        plt.grid()

        for label in ax.xaxis.get_ticklabels():
            label.set_rotation(270)

        plt.subplots_adjust(bottom=0.2)
