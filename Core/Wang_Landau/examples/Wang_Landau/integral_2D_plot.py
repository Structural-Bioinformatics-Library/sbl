#!/usr/bin/python3

import matplotlib.pyplot as plt
import numpy as np




def get_file_name(i,dim,T):
	tmp2 = str(i)+'I2D_use_cone_0_allow_split_0_proba_cone_0.500000_proba_gaussian_0.500000_sigma_1.000000_flat_hist_0.050000.txt'
	return tmp2


dims = [15]
num = 40#170
Ts = ['0.100000']
TT = [0.1]

for dim in dims:
    #T = '0.100000'
    #T = '100000.000000'
    for T in Ts:
        fn = 'error_'+get_file_name(0,dim,T)
        steps = []
        with open(fn) as f:
        	I_res = [[float(x) for x in line.split()] for line in f]
        	for a in I_res:
        		steps.append(a[0])
        
        #print steps
        
        I_data = np.zeros((len(steps),num))
        I_res = []
        I_err = np.zeros((len(steps),num))
        
        for i in range(num):
        	fn = 'error_'+get_file_name(i,dim,T)
        	with open(fn) as f:
        		I_res.append([[float(x) for x in line.split()] for line in f])
        
        for i in range(num):
            for j in range(len(steps)):
                I_err[j,i] = I_res[i][j][1]
        
        
        
        
       
        up = I_err.mean(1) + I_err.std(1)#np.percentile(I_data,i*10,1)
        down = I_err.mean(1) - I_err.std(1)#np.percentile(I_data,100-i*10,1)
        #plt.fill_between(steps, down, up,alpha=0.2,facecolor='blue')
        #plt.fill_between(steps, down, up,alpha = 0.5,facecolor='blue')
        plt.plot(steps,np.median(I_err,1))
        plt.xlabel('number of steps')
        plt.ylabel('median relative error')
        plt.title('errors for I2D')
        #plt.ylim(0,2)
        plt.xscale('log')
        plt.yscale('log')
        plt.legend()
        
    ofn = "I2D_error.pdf"
    plt.savefig(ofn)
    
    L = []
    for T in Ts:
        res = []
        climbs = []
        for i in range(num):
            fn = 'climbs_'+get_file_name(i,dim,0)
            with open(fn) as f:
                res = [[float(x) for x in line.split()] for line in f]
            for r in res:
                if(r[1] - r[0]>30):
                    climbs.append(r[1]-r[0])
        L.append(climbs)
    fig = plt.figure()
    ax=fig.add_subplot(1,1,1)
    #boxnames = ['T = 0.1','T = 100000']
    ax.boxplot(L,showfliers = False)
    #pylab.xticks([1,2],boxnames)
    plt.ylabel('number of steps')
    plt.title('climb times for I2D'        )
    ofn = "I2D_climbs.pdf"
    plt.savefig(ofn)
    

