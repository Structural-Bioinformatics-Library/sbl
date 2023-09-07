import argparse
import os
from os import path
import subprocess
import pdb

class Spectrus_Experiment_options_T:
    def __init__(self):
        default_cpu_count = len(os.sched_getaffinity(0));
        self.parser = argparse.ArgumentParser(description='My parser')

        self.parser.add_argument("--run-mode", dest="run_mode", default="par", help="Run  mode: par (parallel:default) shell dry stats")
        self.parser.add_argument("--experiment_output", dest="exp_path", default=None, help="Directory where the results of the experiment will be saved (default is the experiment name)")
        self.parser.add_argument("--processes", dest="max_processes", type=int, default=default_cpu_count, help=f"Max num of processes run in parallel (default is the number of cpus available : {default_cpu_count })")

    def parse_args(self,args=None):
        if args == None :
            return self.parser.parse_args()
        else :
            return self.parser.parse_args(args)


class Spectrus_Experiment_T:
    # A Spectrus_Experiment correspond to a set of Spectrus runs that need to be considered together
    # for some statistics. It can generate algorithmically the set of runs, run them, then gather info
    # about the runs (through the Spectrus run interface) to compute the experiment-wide statistics
    # A Spectrus Experiment must herit from Spectrus_Experiment_T and implement the following abstract
    # methods :
    # - setup_runs() : creates the run and must append all the command to run in the list self.commands (TODO : replace with a method "add_command()" ?)
    # - compute_stats() : using the Spectrus_run object saved from the setup phase, load the results of interest and compute statistics
    # - write_output() : saves whatever was computed during the statistic phase in files
    def __init__(self,options):
        self.options = options
        self.commands = []

    def run_all_commands(self):
        # run all runs in parallel
        processes = set()
        n = 0
        exit_codes = []
        with open(path.join(self.options.exp_path,"error_log_runs.txt"),"w") as error_f:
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
            unterminated = 0
            for i in exit_codes :
                if i != 0:
                    unterminated += 1
            if unterminated > 0:
                print("Num unfisned processes is ",unterminated)
                sys.exit()

    def setup_output_dir(self):
        if path.exists(self.options.exp_path):
            os.system("rm -r "+self.options.exp_path)
        else :
            os.system("mkdir "+self.options.exp_path)

    def run(self):
        if self.options.run_mode != "stats":
            self.setup_output_dir()

        self.setup_runs()

        # in stat mode only the stats are performed on the data already written in the file
        # system without running again all the runs
        if self.options.run_mode != "stats":
            self.run_all_commands()


        if self.options.run_mode != "shell":
            self.compute_stats()
            self.write_output()
