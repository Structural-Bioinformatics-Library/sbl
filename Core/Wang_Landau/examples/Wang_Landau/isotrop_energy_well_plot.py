import matplotlib.pyplot as plt
import math
import numpy as np
import pylab
import collections

def get_filename(params):
    return '_isotrop_single_well_potential_dim_'+str(params[0])+'_use_cone_'+str(params[1]) + '_allow_split_'+str(params[2]) + '_proba_cone_'+str(params[3]) +'_proba_gaussian_' + str(params[4])+'_sigma_'+str(params[5])+'_flat_hist_'+str(params[6])+'.txt'

dim = str(25)

#0error_WL_simulation_dim_25_use_cone_0_allow_split_0_proba_cone_0.500000_proba_gaussian_1.000000_sigma_0.050000_flat_hist_0.100000
#error_single_well_potential_dim_20_use_cone_0_allow_split_0_proba_cone_0.500000_
#proba_gaussian_1.000000_sigma_1.000000_flat_hist_0.100000
params0 = [dim,'0','0','0.500000','1.000000','1.000000','0.100000']
params1 = [dim,'0','0','0.500000','1.000000','0.100000','0.100000']
params2 = [dim,'0','0','0.500000','1.000000','0.010000','0.100000']
params3 = [dim,'1','0','0.500000','0.000000','0.500000','0.100000']
params4 = [dim,'0','0','0.500000','0.000000','0.500000','0.100000']


num_r = 30

def get_error(params,i):
	filename = get_filename(params)
	with open(str(i)+'error'+filename) as f:
		res = np.array([[float(x) for x in line.split()] for line in f])
	return res

res0 = get_error(params0,0)
res1 = get_error(params1,0)
res2 = get_error(params2,0)
res3 = get_error(params3,0)
res4 = get_error(params4,0)

for i in range(1,num_r):
	res0[:,1] += get_error(params0,i)[:,1]
	res1[:,1] += get_error(params1,i)[:,1]
	res2[:,1] += get_error(params2,i)[:,1]
	res3[:,1] += get_error(params3,i)[:,1]
	print(len(get_error(params4,i)))
	if len(get_error(params4,i)) != len(get_error(params4,i-1)):
		print(i)
		print(get_filename(params4))
		print(get_error(params4,i)[:,0])
	res4[:,1] += get_error(params4,i)[:,1]

res0[:,1] = res0[:,1]/float(num_r)
res1[:,1] = res1[:,1]/float(num_r)
res2[:,1] = res2[:,1]/float(num_r)
res3[:,1] = res3[:,1]/float(num_r)
res4[:,1] = res4[:,1]/float(num_r)
#filename = get_filename(params2)
#with open('error'+filename) as f:
    #res2 = np.array([[float(x) for x in line.split()] for line in f])
    
#filename = get_filename(params1)
#with open('error'+filename) as f:
    #res1 = np.array([[float(x) for x in line.split()] for line in f])    

#filename = get_filename(params0)
#with open('error'+filename) as f:
    #res0 = np.array([[float(x) for x in line.split()] for line in f])
    
#filename = get_filename(params3)
#with open('error'+filename) as f:
    #res3 = np.array([[float(x) for x in line.split()] for line in f])
    
#filename = get_filename(params4)
#with open('error'+filename) as f:
    #res4 = np.array([[float(x) for x in line.split()] for line in f])

fig = plt.figure()
ax=fig.add_subplot(1,1,1)
ax.plot(res0[:,0],res0[:,1],label = 'gaussian, sigma = '+str(float(params0[5])))
ax.plot(res1[:,0],res1[:,1],label = 'gaussian, sigma = '+str(float(params1[5])))
ax.plot(res2[:,0],res2[:,1],label = 'gaussian, sigma = '+str(float(params2[5])))
ax.plot(res3[:,0],res3[:,1],label = 'improved cone on')
ax.plot(res4[:,0],res4[:,1],label = 'improved cone off')
ax.legend()

ax.set_xscale('log')
ax.set_yscale('log')
ax.set_xlabel('step')
ax.set_ylabel('relative error')
ax.set_title('relative error for isotropic potential well in dimension '+dim)

plt.show()
fig.savefig('single_well_isotrop_error.pdf')




def get_L(params,i):
    filename = get_filename(params)
    with open(str(i)+'descents'+filename) as f:
        res = np.array([[float(x) for x in line.split()] for line in f])
    
    L = []
    for r in res:
        L.append(r[1] - r[0])
    return L
    
L0 = get_L(params0,0)
L1 = get_L(params1,0)
L2 = get_L(params2,0)
L3 = get_L(params3,0)
L4 = get_L(params4,0)

for i in range(num_r):
	L0 += get_L(params0,i)
	L1 += get_L(params1,i)
	L2 += get_L(params2,i)
	L3 += get_L(params3,i)
	L4 += get_L(params4,i)

L0 = np.array(L0)/float(num_r)
L1 = np.array(L1)/float(num_r)
L2 = np.array(L2)/float(num_r)
L3 = np.array(L3)/float(num_r)
L4 = np.array(L4)/float(num_r)

BoxName = ['Gaussian \n sigma =' + str(float(params0[5])),'Gaussian \n sigma =' + str(float(params1[5])),'Gaussian \n sigma =' + str(float(params2[5])),'improved \n cone on','improved \n cone off']

fig = plt.figure()
ax=fig.add_subplot(1,1,1)
ax.boxplot([L0,L1,L2,L3,L4],showfliers = False)
pylab.xticks([1,2,3,4,5],BoxName)
ax.set_title('descent times statistics for isotropic potential well in dimension '+dim)
#plt.boxplot(L2)
#plt.show()
fig.savefig('single_well_isotrop_descents.pdf')

#def get_rw_stats(params):
    #filename = get_filename(params)
    #with open('connectivity'+filename) as f:
        #res = np.array([[float(x) for x in line.split()] for line in f])
    
    #trials = [[],[],[]]
    #suc = [[],[],[]]
    #s_tot = [[],[],[]]
    #bins = []
    #for r in res:
	    #bins.append([r[0],r[1]])
	    #n_trials = 0
	    #for i in range(3):
		    #n_trials += r[2+2*i]
	    #for i in range(3):
		#trials[i].append(r[2+2*i]/n_trials)
		#if r[2+2*i] !=0:
			#suc[i].append(r[3+2*i]/r[2+2*i])
		#else:
			#suc[i].append(0)
		#s_tot[i].append(r[3+2*i]/n_trials)
    #return (suc,trials,bins,s_tot)

#(s0,t0,b0,st0) = get_rw_stats(params0)
#(s1,t1,b1,st1) = get_rw_stats(params1)
#(s2,t2,b2,st2) = get_rw_stats(params2)
#(s3,t3,b3,st3) = get_rw_stats(params3)
#(s4,t4,b4,st4) = get_rw_stats(params4)

#for i in range(3):
	#fig = plt.figure()
	#title = 'proportion of proposals starting from bin k in bin k'
	#if i == 0:
		#title+='-1'
	#if i == 2:
		#title+='+1'
	#plt.title(title)
	##plt.plot([t0[i],t1[i],t2[i],t3[i],t4[i]])
	#plt.plot(t0[i],label = 'gaussian, sigma = '+str(float(params0[5])))
	#plt.plot(t1[i],label = 'gaussian, sigma = '+str(float(params1[5])))
	#plt.plot(t2[i],label = 'gaussian, sigma = '+str(float(params2[5])))
	#plt.plot(t3[i],label = 'improved cone on')
	#plt.plot(t4[i],label = 'improved cone off')
	#plt.xlabel('bins')
	#plt.legend()
##plt.show()

#for i in range(3):
	#fig = plt.figure()
	#title = 'acceptance rate of proposals from bin k in bin k'
	#if i == 0:
		#title+='-1'
	#if i == 2:
		#title+='+1'
	#plt.title(title)
	##plt.plot([t0[i],t1[i],t2[i],t3[i],t4[i]])
	#plt.plot(s0[i],label = 'gaussian, sigma = '+str(float(params0[5])))
	#plt.plot(s1[i],label = 'gaussian, sigma = '+str(float(params1[5])))
	#plt.plot(s2[i],label = 'gaussian, sigma = '+str(float(params2[5])))
	#plt.plot(s3[i],label = 'improved cone on')
	#plt.plot(s4[i],label = 'improved cone off')
	#plt.xlabel('bins')
	#plt.yscale('log')
	#plt.legend()
##plt.show()

#for i in range(3):
	#fig = plt.figure()
	#title = 'Total random walk: moves from k in bin k'
	#if i == 0:
		#title+='-1'
	#if i == 2:
		#title+='+1'
	#plt.title(title)
	##plt.plot([t0[i],t1[i],t2[i],t3[i],t4[i]])
	#plt.plot(st0[i],label = 'gaussian, sigma = '+str(float(params0[5])))
	#plt.plot(st1[i],label = 'gaussian, sigma = '+str(float(params1[5])))
	#plt.plot(st2[i],label = 'gaussian, sigma = '+str(float(params2[5])))
	#plt.plot(st3[i],label = 'improved cone on')
	#plt.plot(st4[i],label = 'improved cone off')
	#plt.xlabel('bins')
	#plt.yscale('log')
	#plt.legend()
	#fig.savefig('single_well_isotrop_connectivity_total_'+str(i)+'.pdf')
##plt.show()



#with open('history'+filename) as f:
#    hist = np.array([[int(x) for x in line.split()] for line in f])    
#
#
#for i in range(len(hist)):
#    if i%100 == 0:
#        hist_last = hist[i]
#        hist_last = np.delete(hist_last,0)
#        plt.ylim([0,10])
#        plt.plot(range(len(hist_last)),hist_last)
#        plt.show()
