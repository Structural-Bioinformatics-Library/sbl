import os
import subprocess

class Parallel_execute:
    @staticmethod
    def run_processes(commands_popen, max_processes=None):
        if max_processes is None:
            max_processes = os.cpu_count()-2

        processes = set()
        for cmd in commands_popen:
                # execute in parallel using self.options.max_processes processes
                # create  alist with [exe_name, options and associated values]
                processes.add(subprocess.Popen(cmd))
                if len(processes) >= max_processes:
                    # in theory:wait for the completion of a child process
                    os.wait()
                    # A <- A\B
                    # poll() returns None if the process has not completed
                    # that is, remove from the set processes those which terminated
                    processes.difference_update([p for p in processes if p.poll()is not None])
        # wait for the remaining processes to terminate
        exit_codes = [p.wait() for p in processes]
