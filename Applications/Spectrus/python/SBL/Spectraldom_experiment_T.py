import argparse
import os
from os import path
import subprocess
import sys
import pdb

# This class provides the main options for a Spectraldom experiment. It is used in a number
# of derived classes
class Spectraldom_Experiment_options_T:
    def __init__(self):
        default_cpu_count = len(os.sched_getaffinity(0));
        self.parser = argparse.ArgumentParser(description='My parser')

        self.parser.add_argument("--run-mode", dest="run_mode", default="par", help="Run  mode: par (parallel:default) shell dry stats")
        self.parser.add_argument("--odir", dest="odir", default=None, help="Output directory--default is the experiment name)")
        self.parser.add_argument("--processes", dest="max_processes", type=int, default=default_cpu_count, help=f"Max num of processes run in parallel (default is the number of cpus available : {default_cpu_count })")

    def parse_args(self,args=None):
        if args == None :
            return self.parser.parse_args()
        else :
            return self.parser.parse_args(args)


class Spectraldom_Experiment_T:
    # A Spectraldom_Experiment correspond to a set of Spectraldom runs that need to be considered together
    # for some statistics. It can generate algorithmically the set of runs, run them, then gather info
    # about the runs (through the Spectraldom run interface) to compute the experiment-wide statistics
    # A Spectraldom Experiment must herit from Spectraldom_Experiment_T and implement the following abstract
    # methods :
    # - setup_runs() : creates the run and must append all the command to run in the list self.commands (TODO : replace with a method "add_command()" ?)
    # - compute_stats() : using the Spectraldom_run object saved from the setup phase, load the results of interest and compute statistics
    # - write_output() : saves whatever was computed during the statistic phase in files
    def __init__(self,options):
        self.options = options
        self.commands = []

    def run_all_commands(self):
        # run all runs in parallel
        processes = set()
        n = 0
        exit_codes = []
        with open(path.join(self.options.odir,"error_log_runs.txt"),"w") as error_f:
            for command in self.commands:
                if self.options.run_mode == "dry" or self.options.run_mode == "shell" :
                    print("About to execute "," ".join(command))
                    continue
                elif self.options.run_mode == "par":
                    print("running process " + str(n)); n+=1
                    # execute in parallel using self.options.max_processes processes

                    processes.add(subprocess.Popen(command,stderr = error_f))
                    if len(processes) >= self.options.max_processes:
                        # in theory:wait for the completion of a child process
                        # returns a pair (pid, exit status): just record the status
                        exit_codes.append( os.wait()[1] )
                        # A <- A\B
                        # poll() returns None if the process has not completed
                        # that is, remove from the set processes those which terminated
                        processes.difference_update([p for p in processes if p.poll()is not None])
            # wait for the remaining processes to terminate
            exit_codes += [p.wait() for p in processes]
            aborted = 0
            for i in exit_codes :
                if i != 0:
                    aborted += 1
            if aborted > 0:
                print("Number of aborted processes is ", aborted)
                sys.exit()

    # create the output diectory if it does not exist
    def run(self):
        if self.options.run_mode != "stats":
            if not path.exists(self.options.odir):
              os.system("mkdir "+self.options.odir)

        self.setup_runs()

        # in stat mode only the stats are performed on the data already written in the file
        # system without running again all the runs
        if self.options.run_mode != "stats":
            self.run_all_commands()


        if self.options.run_mode != "shell":
            self.compute_stats()
            self.write_output()
