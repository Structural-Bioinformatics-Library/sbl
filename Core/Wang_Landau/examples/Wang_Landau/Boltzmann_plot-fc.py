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
import pylab
import pdb
from SBL import WL_ATM_plot


#os.chdir("/mydir")

# list of dumped files


def get_file_name(dim,T):
	tmp2 = 'boltzmann_singe_well_T'+str(T) + '__dim_'+str(dim)+'_use_cone_0_allow_split_0_proba_cone_0.500000_proba_gaussian_1.000000_sigma_0.020000_flat_hist_0.100000.txt'
	return tmp2

# Toolbox
#i################################################################################

def find_files_in_directory(odir, name_tag):
        print("here")
        #pdb.set_trace()
        cmd = "find %s -name \"*%s*\"" % (odir, name_tag)
        files = os.popen(cmd).readlines()
        files_list = []
        for file in files:
                #print file.rstrip()
                files_list.append(file.rstrip())
        return files_list

print(find_files_in_directory("odir_T0.01", "Ieps"))
#sys.exit()

def find_directories(odir, name_tag):
        T_regex = re.compile("T(-?[\d\.]+)")
        pairs = []
        print("Directories")
        cmd = "ls -d *%s*" % name_tag
        for dir in os.popen(cmd).readlines():
                dir = dir.rstrip()
                T_rem = T_regex.search(dir)
                if T_rem:
                        pairs.append( (dir, T_rem.group(1)) )
        return pairs

#find_directories(".", "odir")
#sys.exit()

# Plots
#i################################################################################


dim = 20
num = 40
Ts = ['0.010000','0.050000','0.100000','100000.000000']
#Ts = ['0.050000','100000.000000']
#TT = [0.01,100000]


def fig_rsd(odir_tag,dim):
	plt.figure()
	y = []
	boxnames = []
	#for T in Ts:
	for pair in find_directories(".",odir_tag):
		dir_name = pair[0]
		T = pair[1]
		print(T)
		boxnames.append('T = ' + str(T))
		Itot = []
		for fn in find_files_in_directory(dir_name, "Ieps"):
		#for i in range(num):
			Ieps = []
			#fn = str(i) + 'Ieps_'+get_file_name(dim,T)
			with open(fn) as f:
				res = [[float(x) for x in line.split()] for line in f]
			print(res)
			Ieps = np.array(res)[1:len(res),0]
			Itot.append(Ieps)
		Itot = np.array(Itot)
		print(Itot)
		Imean = np.mean(Itot,0)
		Ivar = np.var(Itot,0)
		Isd = np.sqrt(Ivar)
		Icoef_var = Isd / Imean
		print(Icoef_var)
		meanIcoef_var = np.mean(Icoef_var)
		y.append(meanIcoef_var)
	plt.figure()
	#plt.plot(y,'x')
	plt.bar(range(len(Ts)),y,tick_label = boxnames)
	plt.yscale('log')
	plt.ylabel('mean relative standard deviation')
	#plt.tick_label(Ts)
	#plt.show()
	ofn = "Boltzmann_well_Ieps_rsd_dim_" + str(dim)+ ".pdf"
	plt.savefig(ofn)

fig_rsd("odir",dim)

def fig_error(odir_tag,dim):
	plt.figure()
	for pair in find_directories(".",odir_tag):
		dir_name = pair[0]
		T = pair[1]
		#fn = str(0) + 'integral_' +get_file_name(dim,T)


		I_res = []
		steps = []
		num = len(find_files_in_directory(dir_name, "integral"))
		print(num)
		
		for fn in find_files_in_directory(dir_name, "integral"):
			with open(fn) as f:
				steps = []
				for a in [[float(x) for x in line.split()] for line in f]:
					steps.append(a[0])
					
		for fn in find_files_in_directory(dir_name, "integral"):
			#fn = str(i) + 'integral_'+get_file_name(dim,T)
			print(fn)
			with open(fn) as f:
				I_res.append([[float(x) for x in line.split()] for line in f])


		I_err = np.zeros((len(steps),num))
		
		for i in range(num):
			for j in range(len(steps)):
				I_err[j,i] = I_res[i][j][1]

		print("T = ",T)
		print(I_err)
		#print(I_res)
		print(steps)
		plt.plot(steps,np.median(I_err,1),label = 'T = ' + str(T))
	plt.xlabel('number of steps')
	plt.ylabel('median relative error')
	plt.title('errors for potential well, dimension '+str(dim))
	#plt.ylim(0,2)
	plt.xscale('log')
	plt.yscale('log')
	plt.legend()

	ofn = "Boltzmann_well_error_dim_" + str(dim)+ ".pdf"
	plt.savefig(ofn)


fig_error("odir",dim)


def fig_climbs(odir_tag,dim):
	plt.figure()
	L = []
	boxnames = []
	for pair in find_directories(".",odir_tag):
		dir_name = pair[0]
		T = pair[1]
		res = []
		climbs = []
		for fn in find_files_in_directory(dir_name, "climbs"):
			#fn = str(i) + 'climbs_'+get_file_name(dim,T)
			with open(fn) as f:
				res = [[float(x) for x in line.split()] for line in f]
				for r in res:
					if(r[1] - r[0]>30):
						climbs.append(r[1]-r[0])
		L.append(climbs)
		boxnames.append('T = ' + str(T))
	fig = plt.figure()
	ax=fig.add_subplot(1,1,1)
	#boxnames = ['T = 0.01','T = 100000']
	ax.boxplot(L,showfliers = False)
	pylab.xticks([1,2,3,4],boxnames)
	plt.ylabel('number of steps')
	plt.title('climb times for potential well, dimension '+str(dim))

	ofn = "Boltzmann_well_climbs_dim_" + str(dim)+ ".pdf"
	plt.savefig(ofn)

fig_climbs("odir",dim)

def fig_condition_number(odir_tag,dim):
	plt.figure()
	L = []
	boxnames = []
	for pair in find_directories(".",odir_tag):
		dir_name = pair[0]
		T = pair[1]
		#filename = str(0) + 'connectivity_' + get_file_name(dim,T)
		#mat_plot.plot_matrix(filename,'Connectivity_T'+str(T)+'.pdf',False,vmin = 10**(-9),title = 'T = ' + str(float(T)))

		conds = []
		for fn in find_files_in_directory(dir_name, "cond"):
			#fn = str(i) + 'cond_'+get_file_name(dim,T)
			with open(fn) as f:
				res = [[float(x) for x in line.split()] for line in f]
			conds.append(res[0][0])
		L.append(conds)
		boxnames.append('T = ' + str(float(T)))
	fig = plt.figure()
	print(L)
	ax=fig.add_subplot(1,1,1)
	ax.boxplot(L,showfliers = False)
	pylab.xticks([1,2,3,4],boxnames)
	plt.ylabel('condition number')
	plt.yscale('log')
	ofn = "Boltzmann_well_condition_dim_" + str(dim)+ ".pdf"
	plt.savefig(ofn)

def fig_ATMs(odir_tag,dim):
	for pair in find_directories(".",odir_tag):
		dir_name = pair[0]
		T = pair[1]
		for fn in find_files_in_directory(dir_name, "connectivity"):
			WL_ATM_plot.plot_matrix(fn,'Connectivity_T'+str(T)+'.pdf',False,vmin = 10**(-9),title = 'T = ' + str(T))
			break #only one ATM plot per T
			
fig_condition_number("odir",dim)

fig_ATMs("odir",dim)
