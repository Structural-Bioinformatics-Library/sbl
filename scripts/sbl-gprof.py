#! /usr/bin/python

## https://pymotw.com/2/argparse/

## (https://docs.python.org/3/library/argparse.html)

import pdb
import re  #regular expressions
import sys #misc system
import os
import subprocess
import argparse
import sys




# Project
#i################################################################################

class Project:
    # NB: om obtained from vars(options): keys not set have value None
    def __init__(self, om):
        self.options = om

        txt_file = "/tmp/gprof_output.txt"
        cmd = "gprof %s > %s" % (self.options.exe, txt_file)
        print(cmd)
        os.system(cmd)

        self.analyze_gprof(txt_file, self.options.top_n, self.options.cum_threshold)

    def is_float(self, value):
        """Helper function to check if a string can be converted to float."""
        return value.replace('.', '', 1).replace('-', '', 1).isdigit()

    def are_first_three_floats(self, vector):
        # Check if the vector has at least 3 elements
        if len(vector) < 3:
            return False

        # Check if the first three elements are valid floats
        for i in range(3):
            if not self.is_float(vector[i]):
                return False
        return True

    def analyze_gprof(self, fpath, top_n=10, cum_threshold=50.0):
        try:
            with open(fpath, "r") as file:
                lines = file.readlines()
        except FileNotFoundError:
            print(f"Error: File '{fpath}' not found.")
            sys.exit(1)


        flat_profile_start = False
        flat_profile = []

        print(fpath, top_n, cum_threshold)

        # Parse the gprof output to locate the flat profile section
        for line in lines:

            if "Flat profile:" in line:
                flat_profile_start = True
            elif flat_profile_start and line.strip() == "" and len(flat_profile)>0:
                break  # Exit after the flat profile section
            elif flat_profile_start and line.strip():
                flat_profile.append(line.strip())

        # Process flat profile entries
        # 15.93      2.96     2.96 78335788     0.00     0.00  cif::detail::and_condition_impl::test(cif::row_handle) const
        # 13.75      5.50     2.55                             _init
        pattern = r"""
        ^                   # Start of the line
        \s*                 # Optional leading spaces
        ([+-]?\d*\.?\d+)    # Column 1: Floating point number
        \s+                 # Spaces separating columns
        ([+-]?\d*\.?\d+)    # Column 2: Floating point number
        \s+                 # Spaces separating columns
        ([+-]?\d*\.?\d+)    # Column 3: Floating point number
        \s+                 # Spaces separating columns
        (\d+)?              # Column 4: Optional integer
        \s*                 # Optional spaces
        ([+-]?\d*\.?\d+)?   # Column 5: Optional floating point number
        \s*                 # Optional spaces
        ([+-]?\d*\.?\d+)?   # Column 6: Optional floating point number
        \s+                 # Spaces separating columns
        #([\w\-\(\)_]+)      # Column 7: String with alphanumerics, -, _, ()
        (.*)$
        \s*                 # Optional trailing spaces
        $                   # End of the line
        """
        # Compile the regex with verbose mode
        regex = re.compile(pattern, re.VERBOSE)

        functions = []
        cumulative_time = 0.0
        # print("num lines ", len(flat_profile))
        for entry in flat_profile:
            columns = entry.split()

            #if len(columns) < 5 or not columns[0].replace('.', '', 1).isdigit():
            #    continue  # Skip lines that don't represent function entries
            if not self.are_first_three_floats(columns):
                continue

            match = regex.match(entry)

            if match:
                # Extract matched groups
                groups = match.groups()
                # print("Parsed values:", groups)
                # pdb.set_trace()

            percentage_time = float(groups[0])
            cumulative_time += percentage_time
            function_name = groups[6]
            functions.append((percentage_time, cumulative_time, function_name))

            if len(functions) >= top_n or cumulative_time >= cum_threshold:
                break

        # Print results
        msg = "Top %d functions or cumulative_time > %.2f" % (top_n, cum_threshold)
        print(msg)
        print(f"{'Time (%)':>10} {'Cumulative (%)':>15} Function")
        print("-" * 40)
        n = 1
        for percentage, cumulative, name in functions:
            print(n, f"{percentage:>10.2f} {cumulative:>15.2f} {name}")
            n += 1


    def run(self):
        if self.options.exe is None:
            print("provide the exe with -e"); sys.exit()
        if self.options.exe is None:
            print("provide gmon.out or equivalent with -f"); sys.exit()
        gprof = Project(self.options)



#options
#i################################################################################
# ATT: % is the help="" must be double ie %%
# parser = argparse.ArgumentParser(description='My parser')
parser = argparse.ArgumentParser(description='My parser',formatter_class=argparse.ArgumentDefaultsHelpFormatter, allow_abbrev=False)

parser.add_argument("-e", "--exe", dest="exe", help="Executable")
parser.add_argument("-f", "--fname", dest="fpath", default="gmon.out", help="Fname / gmon.out")

parser.add_argument("-n", "--top-n",         dest="top_n", type=int, default=20, help="Top n functions")
parser.add_argument("-t", "--cum-threshold", dest="cum_threshold", type=float, default=80, help="Functions accouting for t% of the time")


#parser.add_argument("-c", action="store_true", dest="cmp", default=False, help="Some action")
# nb: const= requires nargs='?' : if option used without arg, value of const= is used. nb: default is the default is option not used


#(options, args) =
options = parser.parse_args()
# https://docs.python.org/3/library/argparse.html
#options = vars(options) # conversion to dictionary ... if {} needed
proj   = Project(options)
