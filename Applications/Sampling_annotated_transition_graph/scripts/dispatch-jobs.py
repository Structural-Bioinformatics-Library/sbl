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


machines = [ "ascot", "cabestan", "pecheur","machard","mouflage"]
## this function creates a command-line such as <fab -H prussik.inria.fr tree_into_tmp>
# NB the function tree_into_tmp is a python function contained within fabfile.py,
# a file which must be contained in the calling directory

# 1. copy files there
# 2. run job
# 3. move back files



# NB: for each run.
#0. we copy the executable on the target machine
#1. we recreate the fabfile containing the command to  be launched on the 
#remote machine.   this command is called run_hostname, e.g. run_ascot
#2. we copy the config file on the target machine
#3. we lauch the job

# todo: change cmd_on_remote
# todo: copy the correct config file on the target machine
def run_on_machine(password, machine, input_prefix):
    # copy static exe onto the target machine
    cmd = "scp %s/sbl-tg-maker.exe %s:/tmp" % (getenv_or_die("HOME"),  machine)
    os.system(cmd)

    fp_fab = open("fabfile.py", "a")
    machine_run_spec_fnames =[]

    cmd_on_remote = "./sbl-el-tg-maker.exe  --points-file  %s_samples.txt  --number-neighbors 7 --nng-connected 15 --no-popup -v -l" % input_prefix

    print cmd_on_remote

    func_name = "run_%s" % machine

    cmd_fabric = "from fabric.api import run\n"
    cmd_fabric += "from fabric.context_managers import cd\n\n"
    cmd_fabric += "def %s():\n \twith cd(\"/tmp\"):\n \t\trun(\"pwd\")\n\n" % (func_name)
    cmd_fabric += "\t\tcmd=\" %s \"\n\t\trun(cmd)\n\n" % (cmd_on_remote)

    # generate prefix/{raw-data,stats-trrt,stats-tomato}
    # the dirs
    #  cmd ="mkdir -p /tmp/%s/raw-data" % config_opt.prefix
    #   cmd ="mkdir -p %s" % config_opt.prefix
    #    cmd_fabric += "\t\tcmd=\" %s \"\n\t\trun(cmd)\n\n" % (cmd)
    #    print cmd
    #
    #   cmd = "mv %s_* %s/" % (config_opt.prefix, config_opt.prefix)
    #  cmd_fabric += "\t\tcmd=\" %s \"\n\t\trun(cmd)\n\n" % (cmd)
    
     
    cmd ="mv %s ~/mols_archives/landscapes/bln_sampler/" % input_prefix
    cmd_fabric +="\t\tcmd=\" %s \"\n\t\trun(cmd)\n\n" % (cmd)

    fp_fab.write(cmd_fabric)
    fp_fab.close()

    # copy back the results
    #   cmd_copy_back = "rcp -r %s:/tmp/prefix /proj/abs/tempdata/croth/mols_archives/landscapes/bln" % (machine)

def run_on_targets(options):

    fp = open(options.fn_runs)
    os.system("rm -rf fabfile.py")
    cmd = ""
    ctr = 0
    prefixes = []
    for line in fp:
        
        prefixes.append(line)
        
    for prefix in prefixes:
        run_on_machine(options.password, machines[ctr], prefix)
        cmd += "fab -p %s -H %s  run_%s &\n" % (options.password, machines[ctr], machines[ctr])
        # next machine    
        ctr = ctr + 1
        if ctr >= len(machines):
            # run the calculation on the remote machine + generate prefix/{raw-data,stats-trrt,stats-tomato}
            print "Machine list exhausted. exiting...\n"
            print cmd
            #  os.system(cmd)

    return


## parsing the command line
 #i################################################################################

parser = OptionParser()

parser.add_option("-p", "--password", dest="password", default = "", help="ssh password of the user")
parser.add_option("-f", "--filename-init", dest="fn_runs", default = "", help="filename containing the prefixes of all runs to be processed")

## Main
#i################################################################################
(options, args) = parser.parse_args()

#run_on_targets(options)
run_on_targets(options)
