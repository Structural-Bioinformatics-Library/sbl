#! /usr/bin/python

# script to dispatch calculations on the machines of the project.
# see the function  run_on_machine for the details

import os
import pdb
import sys
import re
from Batch_manager import *
from optparse import OptionParser

def getenv_or_die(name):
    if not(name in os.environ.keys()):
        sys.exit(("The env. %s must be defined. exiting." % name))
    else:
        return os.environ.get(name)    

#configuration options
class Config_options:

    random_starts = []

    def __init__(self, machine,app, model, delta, start, lambda_temp, nb_samples, run_nb):
        # load the random starts
        if len(Config_options.random_starts) == 0:
            #f = open("pathsample-mins-ordered-10-lowest.pointd")
            f = open("near_minima_extend_a.txt")
            #f = open("../demos/cluster1-init.txt")

            Config_options.random_starts = f.readlines()
            print "Number of random starts: %s " % len(Config_options.random_starts)
        self.start = start
        self.machine = machine
        self.model = model
        self.delta = delta
        self.itemp = 1
        self.lambda_temp = lambda_temp
        self.nb_samples = nb_samples
        self.str_lambda_temp = "%s" % self.lambda_temp
        self.str_lambda_temp = re.sub("\.",'_', self.str_lambda_temp)
        print start
        if int(start) == 0:
            self.str_start = "centroid1"

        else:
            self.str_start = "nearmin%s" % start

        self.str_delta = "%s" % self.delta
        self.str_delta = re.sub("\.",'_', self.str_delta)

        #self.prefix = "%s_%ssamples_delta_%s_lambda_%s_start_%s" % (self.model,self.nb_samples,self.str_delta,self.str_lambda_temp,self.str_start)
       	self.prefix = "%s_%ssamples_delta_%s_lambda_%s_start_%s_r%s_extend_a" % (self.model,self.nb_samples,self.str_delta,self.str_lambda_temp,self.str_start, run_nb)
        self.fails_temp = 10
        self.fails_delta = 10
        self.tau_delta = 1.0001
        self.app = app
    def dump_config_file(self, run_nb):

        ofname = "config_%s_%s_%s_%s.txt" % (self.machine,self.model,self.app, run_nb)
        fp = open(ofname, "w")
        fp.write("nb_samples %s\n" % self.nb_samples)
        fp.write("prefix %s\n" % self.prefix)
        fp.write("Delta %s\n" % self.delta)
        fp.write("BoltzK 1 \n")
        fp.write("TempInit %s\n" % self.itemp)
        if int(self.start) == 0:
            fp.write("InitPoint %s\n" % Config_options.random_starts[0])
        else :
            fp.write("InitPoint %s\n" % Config_options.random_starts[int(self.start)])    

        fp.write("FailsTemp %s\n" % self.fails_temp)
        fp.write("LambdaTmf %s\n" % self.lambda_temp)
                  
    
        if self.app == "hybrid-bh-trrt-BLN.exe" or "bh-BLN.exe":     
            fp.write("FailsDelta %s\n" % self.fails_delta)
            fp.write("TauDmf %s\n" % self.tau_delta)
            
        fp.close()

        return ofname

  
# list of target machines
#machines = ["ascot"]
#machines = ["cabestan""prussik""didgeridoo""dulfer"]
machines = [ "ascot", "cabestan", "pecheur","machard","mouflage"]
#machines = ["prussik", "windsor", "pecheur","machard", "didgeridoo"]
# this function creates a command-line such as <fab -H prussik.inria.fr tree_into_tmp>
# NB the function tree_into_tmp is a python function contained within fabfile.py,
# a file which must be contained in the calling directory

# 1. copy files there
# 2. run job
# 3. move back files

#deltas = [0.1, 0.2, 0.3, 0.4, 0.5, 0.6]
applications = ["trrt-BLN.exe"]
#applications = ["stratified-trrt-BLN.exe" ]
#applications = ["trrt-BLN.exe", "hybrid-trrt-bh-BLN.exe", "bh-BLN.exe", "stratified-trrt-BLN.exe" ]
#deltas = [1.5, 1.2, 0.8, 0.5]
deltas = [0.5]
delta_mins = [0.1]
starts = [0,1,2,3,4,5,6,7,8,9]
model = ["bln69"]
lambda_temps =  [1.001]
itemp = [1]
rgas = [1]
#nb_samples = [10000, 20000, 50000, 100000]1.001, 
nb_samples = [10000]


# NB: for each run.
#0. we copy the executable on the target machine
#1. we recreate the fabfile containing the command to  be launched on the 
#remote machine.   this command is called run_hostname, e.g. run_ascot
#2. we copy the config file on the target machine
#3. we lauch the job

# todo: change cmd_on_remote
# todo: copy the correct config file on the target machine
def run_on_machine(password, machine, delta, start, lambda_temp, nb_samples, app, run_nb):
    # copy static exe onto the target machine
    cmd = "scp %s/%s %s:/tmp" % (getenv_or_die("HOME"), app , machine)
   # cmd+ = "scp %s/%s %s:/tmp" % (getenv_or_die("HOME"), app , machine)

    
    os.system(cmd)

    fp_fab = open("fabfile.py", "a")
    machine_run_spec_fnames =[]
    # prepare the config file on one target machine
    config_opt = Config_options(machine,app, model[0], delta, start, lambda_temp, nb_samples,run_nb)
    machine_run_spec_fnames.append(config_opt.dump_config_file(run_nb))


    if (app == "stratified-trrt-BLN.exe"):     

   	#config_opt2 = Config_options(machine,app, "bln69_down", delta_mins[0] ,0, lambda_temp, nb_samples)
        config_opt2 = Config_options(machine,app, "bln69_down", delta_mins[0] ,0, 1.1, nb_samples,run_nb)
        machine_run_spec_fnames.append(config_opt2.dump_config_file())


    print machine_run_spec_fnames

    # copy config file onto the target machin

    cmd = "scp %s %s:/tmp" % (machine_run_spec_fnames[0], machine)
    os.system(cmd)

    if (app == "stratified-trrt-BLN.exe"):
        print "stratified"
        cmd = "scp %s %s:/tmp" % (machine_run_spec_fnames[1], machine)

    os.system(cmd)

   # retval = os.getcwd()
   # print "Current working directory %s" % retval

    # prepare a specific fabfile for that machine: function name is 
    if (app == "stratified-trrt-BLN.exe"):
        cmd_on_remote = "./%s -f %s -f %s" %(app, machine_run_spec_fnames[1],  machine_run_spec_fnames[0])
  #  elif app == "trrt-BLN.exe":
#	cmd_on_remote = "./%s -f %s -m ~/mols_archives/landscapes/bln_sampler/wales_10_ss.txt" %(app, machine_run_spec_fnames[0])
    else:	
        #with checkpoints and centroid
        cmd_on_remote = "./%s -f %s -c $MOLS_ARCHIVES_REF/landscapes/bln/oakley_wales_data/checkpoint_gm.txt"%(app, machine_run_spec_fnames[0])

    print cmd_on_remote

    func_name = "run_%s" % machine

    cmd_fabric = "from fabric.api import run\n"
    cmd_fabric += "from fabric.context_managers import cd\n\n"
    cmd_fabric += "def %s():\n \twith cd(\"/tmp\"):\n \t\trun(\"pwd\")\n\n" % (func_name)
    cmd_fabric += "\t\tcmd=\" %s \"\n\t\trun(cmd)\n\n" % (cmd_on_remote)

    # generate prefix/{raw-data,stats-trrt,stats-tomato}
    # the dirs
  #  cmd ="mkdir -p /tmp/%s/raw-data" % config_opt.prefix
    cmd ="mkdir -p %s" % config_opt.prefix
    cmd_fabric += "\t\tcmd=\" %s \"\n\t\trun(cmd)\n\n" % (cmd)
    print cmd

    cmd = "mv %s_* %s/" % (config_opt.prefix, config_opt.prefix)
    cmd_fabric += "\t\tcmd=\" %s \"\n\t\trun(cmd)\n\n" % (cmd)

     
    cmd ="mv %s ~/mols_archives/landscapes/bln_sampler/" % config_opt.prefix
    cmd_fabric +="\t\tcmd=\" %s \"\n\t\trun(cmd)\n\n" % (cmd)

    fp_fab.write(cmd_fabric)
    fp_fab.close()

    # copy back the results
 #   cmd_copy_back = "rcp -r %s:/tmp/prefix /proj/abs/tempdata/croth/mols_archives/landscapes/bln" % (machine)

def run_on_targets(options):

    #pdb.set_trace()

    os.system("rm -rf fabfile.py")
    cmd = ""
    ctr = 0
  #  print deltas
  #  print starts
  #  print nb_samples
  
    starts = [options.start]
    print lambda_temps
    for d in deltas:
        for nb in nb_samples:
            for start in starts:
                for lambda_temp in lambda_temps:

                    run_on_machine(options.password, machines[ctr], d, start, lambda_temp, nb, applications[0])
                    cmd += "fab -p %s -H %s  run_%s &\n" % (options.password, machines[ctr], machines[ctr])

                    # next machine    
                    ctr = ctr + 1
                    if ctr >= len(machines):
                        # run the calculation on the remote machine + generate prefix/{raw-data,stats-trrt,stats-tomato}
                        print "Machine list exhausted. exiting...\n"
    print cmd
    os.system(cmd)
    return

def run_on_targets_different_applications(options):

    #pdb.set_trace()

    os.system("rm -rf fabfile.py")
    cmd = ""
    ctr = 0
  
    #starts = [options.start]
    #starts = [0, 1, 2, 3, 4]
    #starts = [5, 6, 7, 8, 9]
    starts = [7]
    for app in applications:
        for start in starts:
            run_on_machine(options.password, machines[ctr], deltas[0], start, lambda_temps[0], nb_samples[0], app, 0)
        
            cmd += "fab -p \"%s\" -H %s  run_%s &\n" % (options.password, machines[ctr], machines[ctr])

            # next machine    
            ctr = ctr + 1
            if ctr >= len(machines):
                        # run the calculation on the remote machine + generate prefix/{raw-data,stats-trrt,stats-tomato}
                print "Machine list exhausted. exiting...\n"
                print cmd
                os.system(cmd)
                return

    print cmd
    os.system(cmd)

def run_on_targets_from_same_point_just_config(options):

    #pdb.set_trace()

    os.system("rm -rf fabfile.py")
    cmd = ""
    ctr = 0
  
    starts = [options.start]
    
    for app in applications:
        for i in range(5):

            run_on_machine(options.password, machines[0], deltas[0], starts[0], lambda_temps[0], nb_samples[0], app, ctr)
            ctr = ctr + 1

    return


def run_on_targets_from_same_point(options):

    #pdb.set_trace()

    os.system("rm -rf fabfile.py")
    cmd = ""
    ctr = 0
  
    starts = [options.start]
    
    for app in applications:
        for i in range(5):

            run_on_machine(options.password, machines[ctr], deltas[0], starts[0], lambda_temps[0], nb_samples[0], app, ctr)
        
            cmd += "fab -p %s -H %s  run_%s &\n" % (options.password, machines[ctr], machines[ctr])

            # next machine    
            ctr = ctr + 1
            if ctr >= len(machines):
                        # run the calculation on the remote machine + generate prefix/{raw-data,stats-trrt,stats-tomato}
                print "Machine list exhausted. exiting...\n"
                print cmd
                os.system(cmd)
                return
    print cmd
    os.system(cmd)
    return

def run_on_targets_explore(options):

    #pdb.set_trace()

    os.system("rm -rf fabfile.py")
    cmd = ""
    ctr = 0
  
    starts = [1,3,5,7,9]
#    starts = [31,33,35,37,39]
    
    for app in applications:
        for i in range(5):

            run_on_machine(options.password, machines[0], deltas[0], starts[0], lambda_temps[0], nb_samples[0], app, ctr)
        
            cmd += "fab -p %s -H %s  run_%s &\n" % (options.password, machines[ctr], machines[ctr])

            # next machine    
            ctr = ctr + 1
            if ctr >= len(machines):
                        # run the calculation on the remote machine + generate prefix/{raw-data,stats-trrt,stats-tomato}
                print "Machine list exhausted. exiting...\n"
                print cmd
                os.system(cmd)
                return
    print cmd
    os.system(cmd)
    return

    

#     # list of targets
#     targets = "%s" % machines[0]
#     for m in range(1, len(machines)):
#         targets += ",%s" % machines[m]
#     cmd = "fab -H %s  tree_into_tmp" % targets
#     print cmd
#     os.system(cmd)


## parsing the command line
 #i################################################################################

parser = OptionParser()

parser.add_option("-s", "--start", dest="start", help="Initial point for the sampler")
parser.add_option("-p", "--password", dest="password", default = "", help="ssh password of the user")
parser.add_option("-f", "--filename-init", dest="fn_init", default = "", help="filename containing initial points")

## Main
#i################################################################################
(options, args) = parser.parse_args()

#run_on_targets(options)
run_on_targets_from_same_point_just_config(options)
#run_on_targets_different_applications(options)
