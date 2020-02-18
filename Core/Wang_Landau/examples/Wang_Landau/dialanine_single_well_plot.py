import matplotlib.pyplot as plt
import math
import numpy as np
from matplotlib import colors as mcolors
import matplotlib.cm as cm



#with open("figure_cone_dim_50.txt") as textFile:
#    lines = [line.split() for line in textFile]

#print lines

folder = ''

num_repeats = 6

distribs = []
res = []

for i in range(num_repeats):
	with open(folder+str(i)+'diala_distribution0.txt') as f:
		distribs.append(np.array([[float(x) for x in line.split()] for line in f]))
	with open(folder+str(i)+'diala_res.txt') as f:
		res.append(np.array([[float(x) for x in line.split()] for line in f]))
		print(res[i][:,1])

    




fig0 = plt.figure()
ax0=fig0.add_subplot(1,1,1)
ax0.set_xlabel('energy in kcal/mol')
ax0.set_ylabel('volume of energy bin in phase space')
cmap = cm.rainbow(np.linspace(0.0, 1.0, num_repeats))
for i in range(num_repeats):
	ax0.bar(distribs[i][:,0] - distribs[i][0,0],distribs[i][:,2],distribs[i][:,1] - distribs[i][:,0],align='edge',fill=False,label = 'WL results '+str(i),edgecolor = cmap[i])
#ax0.bar(dist_0[:,0] - dist_0[0,0],dist_0[:,2],dist_0[:,1] - dist_0[:,0],align='edge',fill=False,label = 'WL results 1',edgecolor = 'r')
#ax0.bar(dist_1[:,0] - dist_1[0,0],dist_1[:,2],dist_1[:,1] - dist_1[:,0],align='edge',fill=False,label = 'WL results 2',edgecolor = 'y')


ax0.set_yscale('log')
ax0.set_xscale('log')

plt.legend(loc='bottom left')


	
fig = plt.figure()
ax=fig.add_subplot(1,1,1)
ax.set_xlabel('number of steps')
ax.set_ylabel('partition function at T = 300K')
ax.set_title('convergence for dialanine, for 6 different runs')
ax.set_yscale('log')
for i in range(num_repeats):
	ax.plot(res[i][:,0],res[i][:,1],label = "run 1")
#ax.plot(arr[:,0],arr[:,2],label = "run 2")
ax.set_xscale('log')


L = []
for k in range(len(distribs[0])):
	L0 = []
	for i in range(num_repeats):
		L0.append(distribs[i][k,2])
	L.append(L0)
fig = plt.figure()
ax=fig.add_subplot(1,1,1)
ax.set_xlabel('number of steps')
ax.set_ylabel('partition function at T = 300K')
ax.set_title('convergence for dialanine, for 6 different runs')
ax.set_yscale('log')
ax.boxplot(L,showfliers=False)
#ax.plot(arr[:,0],arr[:,2],label = "run 2")
#ax.set_xscale('log')



plt.legend(loc='bottom left')

#fig.savefig("diala_res.pdf")
#fig2.savefig("diala_dist_phase_new.pdf")
#fig3.savefig("diala_dist_boltz_new.pdf")
plt.show()
