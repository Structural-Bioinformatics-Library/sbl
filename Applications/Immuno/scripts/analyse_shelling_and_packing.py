#! /usr/bin/python
import igag_analysis as igag
import matplotlib as mpl
import matplotlib.pyplot as plt

font = {'size': 20}
mpl.rc('font', **font)

UNIT_FIG_WIDTH = 11
UNIT_FIG_HEIGHT = 9

col = igag.Igag_data_collector()#rsp="results_IMGT-1A")
col.fill_dataset()

particles_shelling = []
particles_packing = []
# internal path length
ipl =  []
for entry in col.dataset.entries:
    cpx_ipl = 0
    for particle in entry.packing_shelling_by_atom:
        particles_shelling.append(particle[0])
        particles_packing.append(particle[1])
        cpx_ipl += particle[0]
    ipl.append(cpx_ipl)


fig = plt.figure(figsize=(UNIT_FIG_WIDTH, UNIT_FIG_HEIGHT))
ax = fig.add_subplot("111")
ax.scatter(particles_shelling, particles_packing, alpha=0.4, c='r', lw=0)
ax.set_xlabel("Shelling order of atom")
ax.set_ylabel("Volume ratio of particle")
fig.savefig("all__shelling_vs_packing_scatter.pdf", type="pdf")

fig = plt.figure(figsize=(UNIT_FIG_WIDTH, UNIT_FIG_HEIGHT))
ax = fig.add_subplot("111")
ax.hist(ipl, color="gray", alpha=0.6)
ax.set_xlabel("Internal path length")
fig.savefig("all__internal_path_length_hist.pdf", type="pdf")

        

