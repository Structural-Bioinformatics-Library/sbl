import matplotlib.pyplot as plt
import math
import numpy as np

with open('figure_dual_energy_well_30_proba_darting_0.500000.txt') as f:
    res = np.array([[float(x) for x in line.split()] for line in f])

with open('figure_dual_energy_well_30_proba_darting_0.000000.txt') as f:
    res_nodart = np.array([[float(x) for x in line.split()] for line in f])        


#for i in range(len(hist)):
    #if i%100 == 0:
        #hist_last = hist[i]
        #hist_last = np.delete(hist_last,0)
        #plt.plot(range(len(hist_last)),hist_last)
        #plt.show()


fig = plt.figure()
ax=fig.add_subplot(1,1,1)
ax.plot(res[:,0],res[:,1])
ax.set_xscale('log')
ax.set_yscale('log')
ax.set_xlabel('step')
ax.set_ylabel('relative error')
ax.set_title('relative error for dual well potential in dimension 30')

plt.show()
fig.savefig('dual_well_error.pdf')

fig = plt.figure()
ax=fig.add_subplot(1,1,1)
ax.plot(res[:,0],res[:,2],label = 'darting enabled')
ax.plot(res[:,0],res_nodart[:,2], label = 'darting disabled')
ax.set_xscale('log')
ax.set_xlabel('step')
ax.set_ylabel('proportion of points in well 0')
ax.set_title('proportion of time spent in well 0 for dual well potential in dimension 30')
ax.legend(loc='upper right')
plt.show()

fig.savefig('dual_well_proportion.pdf')
