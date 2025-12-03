#!/usr/bin/env python3

import os
import subprocess
import sys
import pdb
import re  #regular expressions
import sys #misc system
import os
import subprocess
import argparse

################################################################################
# Misc functions
#i################################################################################
def get_models(fpath_list):

    models = []
    lines = open(fpath_list).readlines()
    for line in lines:
        if re.search("^#", line):
            continue
        mods = line.rstrip().split()
        models.extend(mods)
    print(f"Found {len(models)} models")
    return models

def run_external_script(command):
    """
    Executes an external command using subprocess.run and checks for errors.
    """
    try:
        # We use check=True to raise an exception for non-zero exit codes.
        # We use text=True (or encoding='utf-8') for text output.
        # We use shell=False (default and recommended) for direct execution.
        subprocess.run(command, check=True, text=True, stdout=sys.stdout, stderr=sys.stderr)
    except subprocess.CalledProcessError as e:
        print(f"Error executing command: {' '.join(command)}")
        print(f"Return code: {e.returncode}")
        print(f"Output: {e.output}")
        # Optionally, re-raise the error or exit the script
        # raise
    except FileNotFoundError:
        print(f"Error: External script 'sbl-sc-model.py' not found.")
        # raise

################################################################################
# Main
#i################################################################################
class Project:
    # NB: om obtained from vars(options): keys not set have value None
    def __init__(self, om):
        self.m_options = om

    def __call__(self):
        dir_input = "."
        dir_results = "./results"
        models = get_models(self.m_options.m_ifpath)

        if self.m_options.m_mode == "run":
            print("=== Calculations")
            for model in models:
                print(model)
                full_path = os.path.join(dir_input, model)
                command = ["sbl-sc-model.py", "-f", full_path, "--etag", "0.05", "--log"]
                run_external_script(command)

        elif self.m_options.m_mode == "stats":
            # Use '\n' in the print to replicate the printf
            print(f"\n=== Stats")
            for model in models:
                prefix = os.path.splitext(model)[0]
                print(prefix)
                command = ["sbl-sc-model.py", "--mode", "stats", "--idpath", dir_results, "--pattern", prefix]
                run_external_script(command)

        else:
            sys.exit( f"Option unknown {self.m_options.m_mode} => exiting." )

#options
#i################################################################################
# ATT: % is the help="" must be double ie %%
# parser = argparse.ArgumentParser(description='My parser')
parser = argparse.ArgumentParser(description='My parser',formatter_class=argparse.ArgumentDefaultsHelpFormatter, allow_abbrev=False)

parser.add_argument("-f", "--fname", dest="m_ifpath", help="fname containing clusters' names")
parser.add_argument("--mode", dest="m_mode", help="run or stats")

# Ensure all output is immediately flushed, which is helpful when using nohup
# and redirecting output to a file (i.e., when you want to monitor progress)
#sys.stdout.reconfigure(line_buffering=True)

options = parser.parse_args()
proj   = Project(options)
proj()
