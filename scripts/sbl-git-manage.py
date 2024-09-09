#!/usr/bin/python3

import pdb
import re  #regular expressions
import sys #misc system
import os
import argparse
import subprocess
import random
import numpy as np
import warnings



class Project:
    def __init__(self, options):
        warnings.simplefilter("ignore")
        self.options = options
        self.file_to_chains = dict()

        if self.options.dir_s is None or self.options.dir_t is None:
            sys.exit("Missing source or target branch")
        if self.options.pack is None:
            sys.exit("Missing package")

        self.file_changes = []

    def changes_in_file(self, branch_s, branch_t, fpath):
        cmd = "git diff %s..%s -- %s" % (branch_s, branch_t, fpath.rstrip())
        #print(cmd)
        lines = os.popen(cmd).readlines()
        return lines

    def diff_check(self, branch_s, dotm, branch_t):
        msg = "\n+++\t %s %s %s" % (branch_s, dotm, branch_t)
        print(msg)
        cmd = "git diff --name-only %s%s%s" % (branch_s, dotm, branch_t)

        cmd += " --ignore-space-change --ignore-cr-at-eol"
        print("Running command\t", cmd)

        # Core/Cycle_basis_finder/demos/Cycle_basis_finder/data/acrb-chainA.spec
        lines = os.popen(cmd).readlines()
        for fpath in lines:
            fpath = fpath.rstrip()
            if not re.search(self.options.pack, fpath):
                continue
            if self.options.ext is not None and not re.search( (r"\.%s" % self.options.ext), fpath):
                continue

            changes = self.changes_in_file(branch_s, branch_t, fpath)
            if True: #len(changes)>0:
                self.file_changes.append( fpath )
                msg = "File change [%d]: %s" % (len(changes), fpath)
                print(msg)


    # mode : git config core.fileMode false
    # git add --renormalize .
    # https://stackoverflow.com/questions/14564946/git-status-shows-changed-files-but-git-diff-doesnt
    def run(self):
        self.diff_check(self.options.dir_t, "..",  self.options.dir_s)

        self.diff_check(self.options.dir_s, "...", self.options.dir_t)
        self.diff_check(self.options.dir_t, "...", self.options.dir_s)






##================================================================================
#options
parser = argparse.ArgumentParser(description='My parser')
parser.add_argument("-s", "--sb", dest="dir_s", help="Source branch")
parser.add_argument("-t", "--tb", dest="dir_t", help="Target branch")
parser.add_argument("-p", "--gp", dest="pack", help="Group/package -- eg Core/Molecular_distances")

parser.add_argument("--dot", dest="dot_mode", default="...", help="Dot mode  .. or ...")
parser.add_argument("--ext", dest="ext", help="File extension suffix")
parser.add_argument('--fdiff', action="store_true", dest="fdiff", default=False, help="File diff")

parser.add_argument("-a", dest="actions", nargs='+', default=['c'], help="Actions: c:chains h:helices")

options = parser.parse_args()
proj   = Project(options)
proj.run()
