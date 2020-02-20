import os
import subprocess
from SBL import figures_for_frechet
import numpy as np
import argparse
import numpy as np
import matplotlib.pyplot as plt


def interval_type_figure(input_file_name,output_file_name,global_is_true):
    f=open(input_file_name,"r")
    l=["sp sp","sp theta_plus","sp theta_minus","theta_plus theta_plus","theta_plus sp","theta_plus theta_minus","theta_minus theta_minus","theta_minus sp","theta_minus theta_plus"]
    l2=[r'$(\theta_i,\theta_{i+1})$',r'$(\theta_i,\theta^+_{i+1})$',r'$(\theta_i,\theta^-_{i+1})$',r'$(\theta^+_i,\theta^+_{i+1})$',r'$(\theta^+_i,\theta_{i+1})$',r'$(\theta^+_i,\theta^-_{i+1})$',r'$(\theta^-_i,\theta^-_{i+1})$',r'$(\theta^-_i,\theta_{i+1})$',r'$(\theta^-_i,\theta^+_{i+1})$']
    dicoresult=dict()
    for k in l:
        dicoresult[k]=0
    lines=f.read().splitlines()
    n=len(lines)
    for line in lines:
        if(line!=""):
            dicoresult[line.replace("FMS1_","")]+=1
       
    for k in l:
        dicoresult[k]/=(n/100) 
    ax = plt.axes()
    #ax.set_xticks(pos + (width / 2))
    ax.set_xticklabels(l2,rotation='vertical')
    plt.bar(dicoresult.keys(), dicoresult.values())
    plt.ylabel(r"Percentage of cases for each interval types",)
    if(global_is_true):
        plt.xlabel(r"Interval type where $\theta^*$ is found",)
        plt.yscale('log')
    else:
        plt.xlabel(r"Interval type where local minima is found",)
    plt.tight_layout()
    plt.savefig(output_file_name)
    plt.clf()


def number_of_refinement_p_figure(table_refinement_necessary,values_of_p,values_of_n,output_file_name):
    for i in range(0,len(values_of_p)):
        plt.plot(values_of_n,np.sum(table_refinement_necessary[i*10:i*10+10,:],axis=1)*100,label="p=%d"%(p[i-1]))
    plt.xlabel('n')
    plt.ylabel('Percentage of runs for which at least one predicate execution triggers refinement')
    plt.legend()
    plt.savefig(output_file_name)
    plt.clf()
    

def refinement_necessary_p_figure(table_refinement_necessary,values_of_p,values_of_n,output_file_name):
    X=values_of_n
    for i in range(0,len(values_of_p)):
        plt.plot(X,np.sum(table_refinement_necessary[i*10:i*10+10,:],axis=1)/30/X/4*100,label="p=%d"%(p[i-1]))
    plt.xlabel('n')
    plt.ylabel('Percentage of runs for which at least one predicate execution triggers refinement')
    plt.legend()
    plt.savefig(output_file_name)
    plt.clf()

def nroots_p_figure(table_nroots_p,table_n_values,output_file_name):
    meancol=table_nroots_p.mean(axis=1)
    X=np.zeros(meancol.shape)
    for i in range(1,meancol.shape[0]+1):
	    X[i-1]=i*1
    plt.scatter(X,meancol,marker='.')
    plt.xlabel('n')
    plt.ylabel('number of roots for'+ "$F'_p$")
    plt.savefig("nroots.png")
    plt.clf()

def theta_star_vs_bar_figure(table_var,output_file_name):
    plt.scatter(table_var[:,0],table_var[:,1],marker='.')
    plt.plot([0, table_var.max()], [0, table_var.max()], 'k-', color = 'r')
    plt.plot([0, table_var.max()/1.25], [0, table_var.max()], 'k-', color = 'r')
    plt.xlabel(r'$\sigma^2\ using\ \theta^*$')
    plt.ylabel(r'$\sigma^2\ using\  \bar{ \theta }$')
    plt.savefig(output_file_name)
    plt.clf()


parser = argparse.ArgumentParser(description='Reproduce frechet experiments.')
parser.add_argument('-d','--results_directory', metavar='d', type=str,
                    help='path to the folder where results will be stored')

args = parser.parse_args()

#Compare variance of resultant  with Frechet mean on random sets
command="test.exe -o"+  args.results_directory+" -v"
process = subprocess.Popen(command, shell=True, stdout=subprocess.PIPE)
process.wait()
table_var=np.loadtxt('../demos/data/vars-star-vs-bar.txt')
figures_for_frechet.theta_star_vs_bar_figure(table_var,'var-star-vs-bar.pdf')

#launch tests on interval types
command="test.exe -o"+  args.results_directory+" -i"
process = subprocess.Popen(command, shell=True, stdout=subprocess.PIPE)
process.wait()
figures_for_frechet.interval_type_figure('local-root-interval-types.txt','local-minimas-interval-type.pdf',False)
figures_for_frechet.interval_type_figure('global-root-interval-types.txt','local-minimas-interval-type.pdf',True)



