#!/usr/bin/python

from optparse import OptionParser
import sys
import glob, os
import matplotlib.pyplot as plt
from scipy.stats import linregress
import numpy as np
import pdb
import re
import csv
#os.chdir("/mydir")

# list of dumped files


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
                
class Project:


    def __init__(self, options):
        self.options = options
        self.ofiles = []


    def get_file_name(self, param):
        #tmp = '_' + 'sube' + '_' + str(param[0]) + '_' + str(param[1]) + 'n' + str(param[2]) + 'dims_5'
        tmp2 = "_%s_%s_%sn%s_dim_%s" % (self.options.model, param[0], param[1], param[2],options.dim)
        #print tmp
        print tmp2
        return tmp2


    def get_error(self, param,rw_type):
        fn = "travel_time_analysis_"+rw_type + '_errors' + self.get_file_name(param) + '.txt'
        with open(fn) as f_input:
		  return [list(map(float,row)) for row in csv.reader(f_input)]
        #lines = [float(line.rstrip('\n')) for line in open(fn)]
        #return lines

    def get_nsteps(self, param,rw_type):
        fn = "travel_time_analysis_"+rw_type + '_nsteps' + self.get_file_name(param) + '.txt'
        with open(fn) as f_input:
		  return [list(map(float,row)) for row in csv.reader(f_input)]
        #lines = [float(line.rstrip('\n')) for line in open(fn)]
        #return lines
	
    def get_oracle(self, param,rw_type):
        fn = "travel_time_analysis_"+rw_type + '_oracle' + self.get_file_name(param) + '.txt'
        with open(fn) as f_input:
		  return [list(map(float,row)) for row in csv.reader(f_input)]
	  
    def get_travel_times(self,param):
        fn = "travel_time_analysis"+self.get_file_name(param) + '.txt'
        with open(fn) as f_input:
		  return [list(map(float,row)) for row in csv.reader(f_input)]

    def get_label(self,param):
	    label = "W = %s + %s n^%s, dim = %s"   % (param[0], param[1], param[2],options.dim)
	    return label

    def plot_errors(self, rw_type):

        plt.figure()
        for param in self.parameters_list:
                T = self.get_travel_times(param)
                e = np.array(self.get_error(param,rw_type))
                means = e.mean(1)
                std = e.std(1)
                #plt.errorbar(dims,means,std)
                label = self.get_label(param)
                #print T[0]
                #print means
                print e
                print len(e)
                #plt.plot(T[0], means, label = label)#, color='#CC4F1B')
                #plt.fill_between(T[0], means-std, means+std,alpha=0.5)#, edgecolor='#CC4F1B', facecolor='#FF9848')
                #label = 'W = '+ str(param[0]) + ' + ' + str(param[1]) + 'n^' + str(param[2])
                for i in range(1,5):
			    up = np.percentile(e,i*10,1)
			    down = np.percentile(e,100-i*10,1)
			    plt.fill_between(T[0], down, up,alpha=0.2,facecolor='blue')
                

                plt.plot(T[0],means,label = label,color = 'black')
                
                #for i in range(len(e)):
                e = self.get_error(param,rw_type)
                up = np.percentile(e,25,1)
                down = np.percentile(e,75,1)
                #plt.plot(up)
                #plt.plot(down)
                #plt.boxplot(e,showfliers=False)


        plt.legend(loc = 'upper left')
        title = "relative error for " + rw_type
        #plt.title(title)
        #plt.ylim((0,1))
        plt.xlabel('travel_time')
        plt.ylabel('relative error')
        #plt.show()

        # output file
        ofn = "travel-time-dim-%s-Err-%s-%s.png" % (self.options.dim,rw_type, self.options.model)
        plt.savefig(ofn)
        self.ofiles.append(ofn)

    def plot_nsteps(self, rw_type):

        plt.figure()
        for param in self.parameters_list:
                T = self.get_travel_times(param)
                nsteps = np.array(self.get_nsteps(param,rw_type))
                means = nsteps.mean(1)
                std = nsteps.std(1)
                #label = 'W = '+ str(param[0]) + ' + ' + str(param[0]) + 'n^' + str(param[2])
                label = self.get_label(param)

                #plt.loglog(dims,nsteps,label = label)
                plt.plot(T[0], means, label = label)#, color='#CC4F1B')
                plt.fill_between(T[0], means-std, means+std,alpha=0.5)
        plt.yscale('log')
        plt.legend(loc = 'upper left')
        title = "complexity for " + rw_type
        plt.xlabel('travel_time')
        plt.ylabel('points sampled')

        #plt.title(title)
        # output file
        ofn = "travel-time-dim-%s-nsteps-%s-%s.png" % (self.options.dim,rw_type, self.options.model)
        plt.savefig(ofn)
        self.ofiles.append(ofn)
        
    def plot_complexity(self):
        plt.figure()
        for param in self.parameters_list:
                T = self.get_travel_times(param)
                noracle = np.array(self.get_oracle(param,'HMC'))
                means = noracle.mean(1)
                std = noracle.std(1)

                #label = 'W = '+ str(param[0]) + ' + ' + str(param[0]) + 'n^' + str(param[2])
                label = self.get_label(param)

                #plt.loglog(dims,nsteps,label = label)
                plt.plot(T[0], means, label = label)#, color='#CC4F1B')
                plt.fill_between(T[0], means-std, means+std,alpha=0.5)
        #plt.yscale('log')
        plt.legend(loc = 'upper left')
        #title = "complexity for " + 'HMC'
        plt.xlabel('travel_time')
        plt.ylabel('calls to oracle')

        #plt.title(title)
        # output file
        ofn = "travel-time-dim-%s-oracles-%s-%s.png" % (self.options.dim,'HMC', self.options.model)
        plt.savefig(ofn)
        self.ofiles.append(ofn)
 
    def plot_complexity_ratio(self):
        plt.figure()
        for param in self.parameters_list:
                T = self.get_travel_times(param)
                noracle = np.array(self.get_oracle(param,'HMC'))
                nsteps = np.array(self.get_nsteps(param,'HMC'))
                ratios = noracle/nsteps
                means = ratios.mean(1)
                std = ratios.std(1)
                #label = 'W = '+ str(param[0]) + ' + ' + str(param[0]) + 'n^' + str(param[2])
                label = self.get_label(param)

                #plt.loglog(dims,nsteps,label = label)
                plt.plot(T[0], means, label = label)#, color='#CC4F1B')
                plt.fill_between(T[0], means-std, means+std,alpha=0.5)
        #plt.yscale('log')
        #plt.xscale('log')
        plt.legend(loc = 'upper left')
        title = "complexity for " + 'HMC'
        plt.xlabel('travel_time')
        plt.ylabel('calls to oracle per step')

        #plt.title()
        # output file
        ofn = "travel-time-dim-%s-ratio_complexity-%s-%s.png" % (self.options.dim,'HMC', self.options.model)
        plt.savefig(ofn)
        self.ofiles.append(ofn)
        
    def plot_efficiency(self):
        plt.figure()
        for param in self.parameters_list:
                T = self.get_travel_times(param)
                noracle = np.array(self.get_oracle(param,'HMC'))
                nsteps = np.array(self.get_nsteps(param,'HMC'))
                e = np.array(self.get_error(param,'HMC'))
                ratios = (1-e)/noracle
                means = ratios.mean(1)
                std = ratios.std(1)
                #label = 'W = '+ str(param[0]) + ' + ' + str(param[0]) + 'n^' + str(param[2])
                label = self.get_label(param)

                #plt.loglog(dims,nsteps,label = label)
                plt.plot(T[0], means, label = label)#, color='#CC4F1B')
                plt.fill_between(T[0], means-std, means+std,alpha=0.5)
        #plt.yscale('log')
        #plt.xscale('log')
        plt.legend(loc = 'upper left')
        title = "complexity for " + 'HMC'
        plt.xlabel('travel_time')
        plt.ylabel('efficiency')

        #plt.title(title)
        # output file
        ofn = 'var_'+"ratio_complexity-%s-%s.png" % ('HMC', self.options.model)
        plt.savefig(ofn)
        self.ofiles.append(ofn)        
        
        
    def print_slopes(self, rw_type):
        dims = self.get_dims()
        for param in self.parameters_list:
                nsteps = self.get_nsteps(param,rw_type)
                print(linregress(np.log(dims), np.log(nsteps)))


    def run(self):
        #self.parameters_list = [[10,0,0],[30,0,0],[30,4,0.5],[30,4,1],[30,4,1.5],[30,4,2]]
        self.parameters_list = [[30,4,0.5]]
        self.plot_errors('HMC')

        self.plot_nsteps('HMC')
        
        self.plot_complexity()
        self.plot_complexity_ratio()
        #self.plot_efficiency()

        print('HMC')
        #self.print_slopes('HMC')
        print('HAR')
        #self.print_slopes('HAR')
        plt.show()

        for param in self.parameters_list:
                print(self.get_file_name(param))
                self.get_error(param,'HMC')

        for file in glob.glob("HMC_steps*.txt"):
            print(file)

        files_str = ""
        for file in self.ofiles:
                files_str += "%s " % file
        print files_str

