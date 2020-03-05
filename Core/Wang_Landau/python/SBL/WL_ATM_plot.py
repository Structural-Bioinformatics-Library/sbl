import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LogNorm


#if vmin is set to -1, automatically choose the scale. Otherwise, scale is [vmin,1]
def plot_matrix(filename,outFileName,displayNumbers = False,vmin = -1,title = ''):
	with open(filename) as f:
		array = [[float(x) for x in line.split()] for line in f]


	bins = []
	bins_L = []
	for A in array:
		bins.append([A[0],A[1]])
		bins_L.append('['+str(A[0])+','+str(A[1])+']')
		
	n = len(bins)
	M1 = np.zeros((n,n+1))
	M2 = np.zeros((n,n+1))

	for i in range(n):
		k = 3
		while k < len(array[i]):
			j = int(array[i][k])
			if j == -1:
				j = n
			#print(j)
			M1[i,j] = array[i][k+1]/array[i][2]
			M2[i,j] = array[i][k+2]/array[i][2]
			k = k+3

	for i in range(n):
		tot = 0
		for j in range(n):
			tot += M2[i,j]
		M2[i,i] += 1-tot

	if(vmin == -1):
		vmin = 1
		for i in range(n):
			for j in range(n+1):
				if M1[i,j] > 0 and M1[i,j] < vmin:
					vmin = M1[i,j]
				if M2[i,j] > 0 and M2[i,j] < vmin:
					vmin = M2[i,j]
	vmax = 1#max(np.max(M1),np.max(M2))
	print('vmin',vmin)

	LNorm = LogNorm(vmin=vmin, vmax=vmax)

	#plt.figure()
	if displayNumbers:
		fig, ax = plt.subplots(figsize=(20, 10))
	else:
		fig, ax = plt.subplots()
	cax = ax.matshow(M1,norm=LNorm)
	
	if displayNumbers:
		for i in range(n):
			for j in range(n+1):
				c = '%.2E' %M1[i,j]
				ax.text(j, i, str(c), va='center', ha='center')
		
	plt.colorbar(cax)
	#plt.legend()
	if(title != ''):
		plt.title(title, y=-0.1)
	ax.set_yticks(range(len(bins_L)))
	ax.set_yticklabels(bins_L)
	ybins = np.copy(bins_L)
	ybins_L = ybins.tolist()
	ybins_L.append('OUT')
	ax.set_xticks(range(len(bins_L)+1))
	ax.set_xticklabels(ybins_L)#,rotation = 90)
	for tick in ax.get_xticklabels():
		tick.set_rotation(90)
	plt.tight_layout()
	plt.savefig('rw_q_'+outFileName)

	if displayNumbers:
		fig, ax = plt.subplots(figsize=(20, 10))
	else:
		fig, ax = plt.subplots()
	cax = ax.matshow(M2,norm=LNorm)
	
	if displayNumbers:
		for i in range(n):
			for j in range(n+1):
				c = '%.2E' %M2[i,j]
				ax.text(j, i, str(c), va='center', ha='center')
		
	plt.colorbar(cax)
	#plt.legend()
	if(title != ''):
		plt.title(title, y=-0.1)
	ax.set_yticks(range(len(bins_L)))
	ax.set_yticklabels(bins_L)
	ax.set_xticks(range(len(bins_L)+1))
	ax.set_xticklabels(ybins_L)#,rotation = 90)
	for tick in ax.get_xticklabels():
		tick.set_rotation(90)
	plt.tight_layout()	
	plt.savefig('rw_tot_'+outFileName)

#filename = 'no-cone0connectivity_isotrop_single_well_potential_dim_10924_use_cone_0_allow_split_1_proba_cone_0.600000_proba_gaussian_0.000000_sigma_0.200000_flat_hist_0.050000.txt'
#plot_matrix(filename,'mat_diala_no_coneconnectivity'+'.pdf',False)
#plt.show()
