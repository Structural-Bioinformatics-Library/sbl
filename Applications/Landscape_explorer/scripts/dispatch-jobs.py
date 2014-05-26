#! /usr/bin/python

# script to dispatch calculations on the machines of the project.
# see the function  run_on_machine for the details

import os
import pdb
import sys
import re
from optparse import OptionParser

def getenv_or_die(name):
    if not(name in os.environ.keys()):
        sys.exit(("The env. %s must be defined. exiting." % name))
    else:
        return os.environ.get(name)    

#configuration options
class Config_options:

    random_starts = []

    def __init__(self, machine, model, delta, start, lambda_temp, nb_samples):
        # load the random starts
        if len(Config_options.random_starts) == 0:
            f = open("random_quenched_BLN_100.txt")
            Config_options.random_starts = f.readlines()
            print "Number of random starts: %s " % len(Config_options.random_starts)
        self.start = start
        self.machine = machine
        self.model = model
        self.delta = delta
        self.itemp = 1
        self.lambda_temp = lambda_temp
        self.nb_samples = nb_sample
        self.str_lambda_temp = "%s" % self.lambda_temp
        self.str_lambda_temp = re.sub("\.",'_', self.str_lambda_temp)
        if int(start) == 0:
            self.str_start = "gmin"

        else:
            self.str_start = "rand%s" % start

        self.str_delta = "%s" % self.delta
        self.str_delta = re.sub("\.",'_', self.str_delta)

        self.prefix = "%s_%ssamples_delta_%s_lambda_%s_start_%s" % (self.model,self.nb_samples,self.str_delta,self.str_lambda_temp,self.str_start)

        self.config_file = "config_%s_%s_%ssamples_delta_%s_lamdba_%s_start_%s.txt" (self.machine,self.model,self.nb_samples,self.str_delta,self.str_lambda_temp,self.str_start)

        self.fails_delta = 100
        self.tau_delta = 1.0001

    def dump_config_file(self):

        ofname = "config_%s_%s_%s.txt" % (self.machine,self.model,self.app)
        fp = open(ofname, "w")
        fp.write("nb_samples %s\n" % self.nb_samples)
        fp.write("prefix %s\n" % self.prefix)
        fp.write("Delta %s\n" % self.delta)
        fp.write("Boltzk 1 \n")
        fp.write("TempInit %s\n" % self.itemp)
        if int(self.start) == 0:
            fp.write("InitPoint %s\n" % Config_options.random_starts[0])
        else :
            fp.write("InitPoint %s\n" % Config_options.random_starts[int(self.start)])    

        fp.write("FailsMin %s\n" % self.fails_min)
        fp.write("FailsTrans %s\n" % self.fails_trans)
        fp.write("LambdaTmf %s\n" % self.lambda_temp)
        fp.write("Delta %s\n" % self.delta)
        fp.write("TempInit %s\n" % self.itemp)
        if int(self.start) == 0:
            fp.write("InitPoint %s\n" % Config_options.random_starts[0])
        else :
            fp.write("InitPoint %s\n" % Config_options.random_starts[int(self.start)])    
        
        fp.close()
        
    
        if self.app == "hybrid-bh-trrt-BLN.exe" or "bh-BLN.exe":     
            fp.write("FailsDelta %s\n" % self.fails_delta)
            fp.write("TauDmf %s\n" % self.tau_delta)
            

        return ofname

  
# list of target machines
#machines = ["ascot"]
#machines = ["cabestan""prussik""didgeridoo"]
machines = ["prussik", "ascot", "cabestan", "windsor", "pecheur","machard", "didgeridoo"]

# this function creates a command-line such as <fab -H prussik.inria.fr tree_into_tmp>
# NB the function tree_into_tmp is a python function contained within fabfile.py,
# a file which must be contained in the calling directory

# 1. copy files there
# 2. run job
# 3. move back files

#deltas = [0.1, 0.2, 0.3, 0.4, 0.5, 0.6]
applications = ["trrt-BLN.exe", "hybrid-bh-trrt-BLN.exe", "bh-BLN.exe", "stratified-trrt-BLN.exe" ]
deltas = [0.8]
model = ["bln69"]
lambda_temps =  [1.001]
itemp = [1]
rgas = [1]
#nb_samples = [10000, 20000, 50000, 100000]1.001, 
nb_samples = [20000]


# NB: for each run.
#0. we copy the executable on the target machine
#1. we recreate the fabfile containing the command to  be launched on the 
#remote machine.   this command is called run_hostname, e.g. run_ascot
#2. we copy the config file on the target machine
#3. we lauch the job

# todo: change cmd_on_remote
# todo: copy the correct config file on the target machine
def run_on_machine(machine, delta, start, lambda_temp, nb_samples, app):
    # copy static exe onto the target machine
    cmd = "scp %s/%s %s:/tmp" % (getenv_or_die("HOME"), app , machine)
    os.system(cmd)

    fp_fab = open("fabfile.py", "a")
            
    # prepare the config file on one target machine
    config_opt = Config_options(machine, model[0], start, delta, lambda_temp, nb_samples)
    machine_run_spec_fnames.append(config_opt.dump_config_file())

    if (app == "stratified-trrt-BLN.exe"):
        config_opt2 = Config_options(machine, "bln69_down", 0 , delta_mins, lambda_temp, nb_samples)
        machine_run_spec_fnames.append(config_opt2.dump_config_file())


    print machine_run_spec_fname

    # copy config file onto the target machin

    cmd = "scp %s %s:/tmp" % (machine_run_spec_fname[0], machine)
    os.system(cmd)

    if (app == "stratified-trrt-BLN.exe"):

        cmd = "scp %s %s:/tmp" % (machine_run_spec_fname[1], machine)

    os.system(cmd)

   # retval = os.getcwd()
   # print "Current working directory %s" % retval

    # prepare a specific fabfile for that machine: function name is 
    if (app != "stratified-trrt-BLN.exe"):
        cmd_on_remote = "%s -f %s -f %s" %(app, machine_run_spec_fname[0],  machine_run_spec_fname[1])
    else:
        cmd_on_remote = "%s -f %s "%(app, machine_run_spec_fname[0])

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

                    run_on_machine(machines[ctr], d, start, lambda_temp, nb)
                    cmd += "fab -H %s  run_%s &\n" % (machines[ctr], machines[ctr])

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
  
    starts = [options.start]

    for app in applications:
        
        run_on_machine(machines[ctr], deltas[0], starts[0], lambda_temps[0], nb_samples[0], app)
        
        cmd += "fab -H %s  run_%s &\n" % (machines[ctr], machines[ctr])

        # next machine    
        ctr = ctr + 1
        if ctr >= len(machines):
                        # run the calculation on the remote machine + generate prefix/{raw-data,stats-trrt,stats-tomato}
                        print "Machine list exhausted. exiting...\n"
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

## Main
#i################################################################################
(options, args) = parser.parse_args()

#run_on_targets(options)
run_on_targets_different_applications(options)
