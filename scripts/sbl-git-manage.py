#!/usr/bin/env python3

import pdb
import re  #regular expressions
import sys #misc system
import os
import argparse
import subprocess
import random
import numpy as np
import warnings

"""
Script to each the comparison of two branches with git diff --name-only,
1. list the files which changes
2.  generate the commands  to inspect the individual changes, and to the cherry picking to move files into another branch

Main options:
-s -t : the 2 branches
--action : diff to diff the content of the 2 files; checkout: to checkout the file from another branch
-- mode zig: sourt .. target ; zag: target to source; zz: both
"""
class Project:
    def __init__(self, options):
        warnings.simplefilter("ignore")
        self.options = options
        self.file_to_chains = dict()

        if self.options.dir_s is None or self.options.dir_t is None:
            sys.exit("Missing source or target branch")

        self.file_changes = []
        self.cmds = []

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
            if self.options.pack is not None and not re.search(self.options.pack, fpath):
                continue
            if self.options.ext is not None and not re.search( (r"\.%s" % self.options.ext), fpath):
                continue

            changes = self.changes_in_file(branch_s, branch_t, fpath)
            if len(changes)>0:
                self.file_changes.append( fpath )
                msg = "\nFile change [%d]: %s" % (len(changes), fpath)
                print(msg)

                if self.options.action == "diff":
                    cmd = "git diff %s%s%s -- %s" % (branch_s, dotm, branch_t, fpath)
                    self.cmds.append(cmd)
                elif self.options.action == "checkout":
                    cmd = "git checkout %s -- %s" % (branch_t, fpath)
                    self.cmds.append(cmd)

        if len(self.cmds)>0:
            print("\nCommand :")
            print("\n".join(self.cmds))



    # mode : git config core.fileMode false
    # git add --renormalize .
    # https://stackoverflow.com/questions/14564946/git-status-shows-changed-files-but-git-diff-doesnt
    def run(self):

        if self.options.mode_zz == "zig" or self.options.mode_zz == "zz":
            self.diff_check(self.options.dir_s, "...", self.options.dir_t)

        if self.options.mode_zz == "zag" or self.options.mode_zz == "zz":
            self.diff_check(self.options.dir_t, "...", self.options.dir_s)

        if self.options.mode_zz == "zz":
            self.diff_check(self.options.dir_t, "..",  self.options.dir_s)




##================================================================================
#options
parser = argparse.ArgumentParser(description='My parser')
parser.add_argument("-s", "--sb", dest="dir_s", help="Source branch")
parser.add_argument("-t", "--tb", dest="dir_t", help="Target branch")
parser.add_argument("-p", "--gp", dest="pack", help="Group/package -- eg Core/Molecular_distances")
parser.add_argument("-m", "--mode", dest="mode_zz", default="zig", help="zig zag zz")

parser.add_argument("--ext", dest="ext", help="File extension suffix to filter files")
parser.add_argument('--action', dest="action", help="Action: diff checkout")

parser.add_argument("-a", dest="actions", nargs='+', default=['c'], help="Actions: c:chains h:helices")

options = parser.parse_args()
proj   = Project(options)
proj.run()
