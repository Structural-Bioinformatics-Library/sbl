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


from SBL.SBL_git_utils import *


"""
Script to each the comparison of two branches with git diff --name-only,
1. list the files which changes
2.  generate the commands  to inspect the individual changes, and to the cherry picking to move files into another branch

Main options:
-s -t : the 2 branches
--action : diff to diff the content of the 2 files; checkout: to checkout the file from another branch
-- mode zig: source .. target ; zag: target to source; zz: both
"""
class Project:
    def __init__(self, options):
        warnings.simplefilter("ignore")
        self.options = options
        self.file_to_chains = dict()

        if self.options.fpath_commit_log is None and (self.options.dir_s is None or self.options.dir_t is None):
            sys.exit("Missing source or target branch")

        self.file_changes = []
        self.cmds = []

    def changes_in_file(self, branch_s, branch_t, fpath):
        # nb: we move at the root, since the fpaths are given from the root dir of the repo
        sbl_dir = os.environ.get("SBL_DIR")
        assert(sbl_dir is not None)
        os.chdir(sbl_dir)

        cmd = "git diff %s..%s -- %s" % (branch_s, branch_t, fpath.rstrip())
        #lines = os.popen(cmd).readlines()
        result = subprocess.run(cmd, shell=True, capture_output=True, text=True, encoding="latin-1")
        lines = result.stdout.splitlines()

        return lines

    def diff_check(self, branch_s, dotm, branch_t):
        msg = "\n+++\t %s %s %s" % (branch_s, dotm, branch_t)
        print(msg)
        cmd = "git diff --name-only %s%s%s" % (branch_s, dotm, branch_t)

        cmd += " --ignore-space-change --ignore-cr-at-eol"
        print("Running command\t", cmd)

        # Core/Cycle_basis_finder/demos/Cycle_basis_finder/data/acrb-chainA.spec
        # lines = os.popen(cmd).readlines()
        result = subprocess.run(cmd, shell=True, capture_output=True, text=True, encoding="latin-1")
        lines = result.stdout.splitlines()

        packs = set()
        for fpath in lines:
            fpath = fpath.rstrip()
            if self.options.pack is not None:
                s = re.search(self.options.pack, fpath)
                if re.search(self.options.pack, fpath) is None:
                    continue
            if self.options.ext is not None:
                if re.search( (r"\.%s" % self.options.ext), fpath) is None:
                    continue

            print("-- Checking ", fpath)
            changes = self.changes_in_file(branch_s, branch_t, fpath)
            if len(changes)>0:
                tmp = re.split(r"/", fpath)
                if tmp[0] == "Core" or tmp[0]=="Models" or tmp[0]=="Applications":
                    packs.add(tmp[1])

                self.file_changes.append( fpath )
                msg = "\nFile change [%d lines]: %s" % (len(changes), fpath)
                print(msg)

                if self.options.action == "diff":
                    cmd = "git diff %s%s%s -- %s" % (branch_s, dotm, branch_t, fpath)
                    self.cmds.append(cmd)
                # git checkout replaces one file
                elif self.options.action == "replace" or self.options.action == "checkout":
                    cmd = "git checkout %s -- %s" % (branch_t, fpath)
                    self.cmds.append(cmd)
                # merge one file: git checkout -p exp/ksubspace -- path/to/file
                elif self.options.action == "merge-file":
                    cmd = "git restore --source=%s --merge %s" % (branch_t, fpath)
                    self.cmds.append(cmd)
                # merge interactive
                elif self.options.action == "merge-int":
                    cmd = "git checkout -p %s -- %s" % (branch_t, fpath)
                    self.cmds.append(cmd)


        if len(self.cmds)>0:
            print("\n\n=== Recap of commands to inspect the details:")
            print("\n".join(self.cmds))


        print("\nUnique packages with changes", packs)


    def ancestry(self, A, B):
        # A merged into B
        cmd = ["git",  "merge-base",  A, B]
        result = subprocess.run(cmd, capture_output=True, text=True, check=True)
        hcode = result.stdout.strip()
        print("=== hash code of the divergent point is ", hcode)

        # merges that brought commits from A into B
        cmd = ["git", "log", B, "--merges", "--ancestry-path", f"{hcode}..{B}"]
        log = subprocess.check_output(cmd, text=True).strip()
        msg = "=== merge commits into %s after diverging from %s:\n\n" % (B,A)
        print(msg, log)

    # mode : git config core.fileMode false
    # git add --renormalize .
    # https://stackoverflow.com/questions/14564946/git-status-shows-changed-files-but-git-diff-doesnt
    def run(self):

        # using a list of commit hashs, count lines commited by a user
        if self.options.fpath_commit_log is not None and os.path.exists(self.options.fpath_commit_log):
            extensions=(".py", ".cpp", ".hpp")
            extensions_str = ' '.join(list(extensions))

            commits = []
            with open(self.options.fpath_commit_log, "r") as f:
                commits = [line.strip() for line in f if line.strip()]

            infos = SBL_git_utils.get_commits_name_date_lines(commits, extensions)

            for commit, ndl in infos.items():
                msg = "(%s; %s) %s added %s lines in files [%s]" % (ndl[0], ndl[1], commit, ndl[2], extensions_str)
                print(msg)

        elif self.options.action == "ancestry":
            assert self.options.dir_s is not None
            assert self.options.dir_t is not None

            self.ancestry(self.options.dir_s, self.options.dir_t)
        else:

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
parser.add_argument("-p", "--gp", dest="pack", default=None, help="Group/package -- eg Core/Molecular_distances")
parser.add_argument("-m", "--mode", dest="mode_zz", default="zig", help="Source vs target: zig zag zz")
parser.add_argument("--commits", dest="fpath_commit_log", default=None, help="List of commits--count num lines added per commit")
parser.add_argument("--ext",    dest="ext", default=None, help="File extension suffix to filter files")
parser.add_argument('--action', dest="action", default=None, help="Action: diff ancestry checkout/replace merge-ffile merge-int(eractive)")


options = parser.parse_args()
proj   = Project(options)
proj.run()
