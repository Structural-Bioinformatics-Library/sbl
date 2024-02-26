#!/usr/bin/python3


import matplotlib.pyplot as plt
import numpy as np



def get_file_name(i,dim):
	tmp2 = 'integral_'+str(i)+'gaussian_dim_'+str(dim)+'_use_cone_1_allow_split_0_proba_cone_0.500000_proba_gaussian_0.100000_sigma_0.100000_flat_hist_0.010000.txt'
	return tmp2


dims = [2,5,15]
num = 50#170

for dim in dims:
    fn = get_file_name(0,dim)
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
    	fn = get_file_name(i,dim)
    	with open(fn) as f:
    		I_res.append([[float(x) for x in line.split()] for line in f])
    
    for i in range(num):
        for j in range(len(steps)):
            I_err[j,i] = abs(1-I_res[i][j][1])
            I_data[j,i] = I_res[i][j][1]
    
    
    
    
    #for i in range(1,5):
    up = I_data.mean(1) + I_data.std(1)#np.percentile(I_data,i*10,1)
    down = I_data.mean(1) - I_data.std(1)#np.percentile(I_data,100-i*10,1)
    #plt.fill_between(steps, down, up,alpha=0.2,facecolor='blue')
    plt.fill_between(steps, down, up,alpha = 0.5,facecolor='blue')
    plt.plot(steps,I_data.mean(1),color = 'black')
    plt.xlabel('number of steps')
    plt.xlabel('estimation of the integral')
    plt.title('Gaussian integal in dimension '+str(dim))
    plt.ylim(0,2)
    #plt.yscale('log')
    #plt.xscale('log')
    
    ofn = "Gaussian_integral_dim_" + str(dim)+".pdf"
    plt.savefig(ofn)
    
    plt.figure()
    up = I_err.mean(1) + I_err.std(1)#np.percentile(I_data,i*10,1)
    down = I_err.mean(1) - I_err.std(1)#np.percentile(I_data,100-i*10,1)
    #plt.fill_between(steps, down, up,alpha=0.2,facecolor='blue')
    plt.fill_between(steps, down, up,alpha = 0.5,facecolor='blue')
    plt.plot(steps,I_err.mean(1),color = 'black')
    plt.xlabel('number of steps')
    plt.xlabel('relative error')
    plt.title('Gaussian integal in dimension '+str(dim))
    plt.ylim(0,1)
    
    ofn = "Gaussian_integral_error_dim_" + str(dim)+ ".pdf"
    plt.savefig(ofn)
    #plt.yscale('log')
    #plt.xscale('log')
    plt.show()

