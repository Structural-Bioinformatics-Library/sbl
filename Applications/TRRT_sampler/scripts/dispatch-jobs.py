#! /usr/bin/python

# script to dispatch calculations on the machines of the project.
# see the function  run_on_machine for the details

import os
import pdb
import sys
import re

def getenv_or_die(name):
    if not(name in os.environ.keys()):
        sys.exit(("The env. %s must be defined. exiting." % name))
    else:
        return os.environ.get(name)    

#configuration options
class Config_options:

    def __init__(self, machine, model, delta, start, itemp, lambda_temp, rgas, nb_samples, fails_min, fails_trans):
        self.machine = machine
        self.model = model
        self.delta = delta
        self.start = start
        self.itemp = itemp
        self.lambda_temp = lambda_temp
        self.rgas = rgas
        self.nb_samples = nb_samples
        self.fails_min = fails_min
        self.fails_trans = fails_trans

        self.str_lambda_temp = "%s" % self.lambda_temp
        self.str_lambda_temp = re.sub("\.",'_', self.str_lambda_temp)
        
        self.str_delta = "%s" % self.delta
        self.str_delta = re.sub("\.",'_', self.str_delta)

        self.prefix = "%s_%ssamples_delta_%s_lambda_%s_start_%s" % (self.model,self.nb_samples,self.str_delta,self.str_lambda_temp,self.start)

    def dump_config_file(self):

        ofname = "config_%s_%s_%ssamples_delta_%s_lamdba_%s_start_%s.txt" % (self.machine,self.model,self.nb_samples,self.str_delta,self.str_lambda_temp,self.start)
        fp = open(ofname, "w")
        fp.write("nb_samples %s\n" % self.nb_samples)
        fp.write("prefix %s\n" % self.prefix)
        fp.write("Rgas %s\n" % self.rgas)
        fp.write("FailsMin %s\n" % self.fails_min)
        fp.write("FailsTrans %s\n" % self.fails_trans)
        fp.write("LambdaTmf %s\n" % self.lambda_temp)
        fp.write("Delta %s\n" % self.delta)
        fp.write("TempInit %s\n" % self.itemp)
        if self.start == 0:
            fp.write("InitPoint %s\n" % self.init_points[0])
        elif :
            fp.write("InitPoint %s\n" % self.init_point[self.start])    
        
        fp.close()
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

deltas = [0.5]
#deltas = [0.05, 0.5, 1]

#deltas = [1]
#starts = ["gmin", "rand97", "psaddle"]
starts = ["rand98"]

model = ["bln69"]
lambda_temps =  [1.1, 1.5, 1.01, 1.05, 1.001, 1.005]
itemp = [1]
rgas = [1]
#nb_samples = [10000, 20000, 50000, 100000]1.001, 
nb_samples = [10000]
fails_min = [10]
fails_trans = [100]

# NB: for each run.
#0. we copy the executable on the target machine
#1. we recreate the fabfile containing the command to  be launched on the 
#remote machine.   this command is called run_hostname, e.g. run_ascot
#2. we copy the config file on the target machine
#3. we lauch the job

# todo: change cmd_on_remote
# todo: copy the correct config file on the target machine
def run_on_machine(machine, delta, start, lambda_temp, nb_samples):
    # copy static exe onto the target machine
    cmd = "scp %s/trrt-sampler-BLN.exe  %s:/tmp" % (getenv_or_die("HOME"), machine)
    os.system(cmd)

    fp_fab = open("fabfile.py", "a")
            
    # prepare the config file on one target machine
    config_opt = Config_options(machine, model[0], delta, start, itemp[0], lambda_temp, rgas[0], nb_samples, fails_min[0], fails_trans[0])
    machine_run_spec_fname = config_opt.dump_config_file()
    print machine_run_spec_fname

    # copy config file onto the target machin
    cmd = "scp %s %s:/tmp" % (machine_run_spec_fname,machine)
    os.system(cmd)

   # retval = os.getcwd()
   # print "Current working directory %s" % retval

    # prepare a specific fabfile for that machine: function name is 
    cmd_on_remote = "./trrt-sampler-BLN.exe -f %s -n nnq_l -e g -t 4" %(machine_run_spec_fname)
    print cmd_on_remote

    func_name = "run_%s" % machine

    cmd_fabric = "from fabric.api import run\n"
    cmd_fabric += "from fabric.context_managers import cd\n\n"
    cmd_fabric += "def %s():\n \twith cd(\"/tmp\"):\n \t\trun(\"pwd\")\n\n" % (func_name)
    cmd_fabric += "\t\tcmd=\" %s \"\n\t\trun(cmd)\n\n" % (cmd_on_remote)

    # generate prefix/{raw-data,stats-trrt,stats-tomato}
    # the dirs
  #  cmd ="mkdir -p /tmp/%s/raw-data" % config_opt.prefix
    cmd ="mkdir -p %s/raw-data" % config_opt.prefix
    cmd_fabric += "\t\tcmd=\" %s \"\n\t\trun(cmd)\n\n" % (cmd)
    print cmd

   # cmd ="mkdir -p /tmp/%s/stats-trrt" % config_opt.prefix
    cmd ="mkdir -p %s/stats-trrt" % config_opt.prefix

    cmd_fabric += "\t\tcmd=\" %s \"\n\t\trun(cmd)\n\n" % (cmd)

    #cmd ="mkdir -p /tmp/%s/stats-tomato" % config_opt.prefix
    cmd ="mkdir -p %s/stats-tomato" % config_opt.prefix

    cmd_fabric += "\t\tcmd=\" %s \"\n\t\trun(cmd)\n\n" % (cmd)
    # move the generated files into the dirs
    cmd ="mkdir -p %s/stats-tomato" % config_opt.prefix

   # cmd = "mv %s* /tmp/%s/raw-data/" % (config_opt.prefix, config_opt.prefix)
    
    cmd = "mv %s_* %s/raw-data/" % (config_opt.prefix, config_opt.prefix)
    cmd_fabric += "\t\tcmd=\" %s \"\n\t\trun(cmd)\n\n" % (cmd)

   # cmd = "mv stats* /tmp/%s/stats-trrt/" % config_opt.prefix
    cmd = "mv stats* %s/stats-trrt/" % config_opt.prefix

    cmd_fabric += "\t\tcmd=\" %s \"\n\t\trun(cmd)\n\n" % (cmd)
    
   # cmd = "mv tomato* /tmp/%s/stats-tomato/" % config_opt.prefix
    cmd = "mv tomato* %s/stats-tomato/" % config_opt.prefix

    cmd_fabric += "\t\tcmd=\" %s \"\n\t\trun(cmd)\n\n" % (cmd)
    # move the results into mols_archives
    
    cmd ="mv %s ~/mols_archives/landscapes/bln_sampler/" % config_opt.prefix
    cmd_fabric +="\t\tcmd=\" %s \"\n\t\trun(cmd)\n\n" % (cmd)
    fp_fab.write(cmd_fabric)
    fp_fab.close()

    # copy back the results
 #   cmd_copy_back = "rcp -r %s:/tmp/prefix /proj/abs/tempdata/croth/mols_archives/landscapes/bln" % (machine)

def run_on_targets():

    #pdb.set_trace()

    os.system("rm -rf fabfile.py")
    cmd = ""
    ctr = 0
  #  print deltas
  #  print starts
  #  print nb_samples
    print lambda_temps
    for d in deltas:
        for start in starts:
            for nb in nb_samples:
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


#     # list of targets
#     targets = "%s" % machines[0]
#     for m in range(1, len(machines)):
#         targets += ",%s" % machines[m]
#     cmd = "fab -H %s  tree_into_tmp" % targets
#     print cmd
#     os.system(cmd)

run_on_targets()
