#! /usr/bin/python3

import os
import sys
import pdb
import re  #regular expressions
import sys #misc system
import os
import subprocess
import argparse



# Vmd_file_creator
#i################################################################################
class Vmd_file_creator:

    def __init__(self, options,original_spectrus = False):
        self.options = options
        print(self.options)
        self.original_spectrus = original_spectrus

    def run(self):
        resids = []
        with open(self.options.ifn_pdb) as pf:
            for line in pf:
                if line.startswith("ATOM") and line[13:15]=="CA":
                    resid = line[22:26].strip()
                    if resid in resids:
                        print("WARNING: double CA", resid, file=sys.stderr)
                        continue
                    resids.append(line[22:26].strip())

        clusters = []
        with open(self.options.ifn_clusters) as cf:
            for line in cf:
                if line.strip() and line[0] != "#":
                    clusters.append(line.split()[1].strip() if self.original_spectrus else line.strip())

        # make sure each resid has its cluster index
        if len(resids) != len(clusters):
            print("ERROR", len(resids), len(clusters), file=sys.stderr)

        # groups all resids of the same cluster
        cl_rid = {}
        for i in range(len(resids)):
            if clusters[i] not in cl_rid:
                cl_rid[clusters[i]] = set()
            cl_rid[clusters[i]].add(resids[i])

        # dump selection
        print(os.path.basename(self.options.ifn_pdb))
        ofn = "vmd-%s.vmd" % re.sub("\.\w{3}$", "", os.path.basename(self.options.ifn_clusters))
        fp = open(ofn, "w")
        fp.write( "mol new {0}".format(os.path.abspath(self.options.ifn_pdb)) )
        for cl in cl_rid:
            fp.write("mol representation Licorice 0.300000 12.000000 12.000000")
            fp.write("mol color ColorID {0}".format(cl))
            fp.write("mol selection {{resid {0}}}".format(" ".join(sorted(list(cl_rid[cl])))))
            fp.write("mol material Opaque")
            fp.write("mol addrep top")
        fp.close()
        print( ("Dumped " + ofn) )


if __name__=="__main__":
    # options
    #i################################################################################
    parser = argparse.ArgumentParser(description='My parser')

    parser.add_argument("-f", "--pdb-fname",      dest="ifn_pdb",      help="PDB file of the model")
    parser.add_argument("-c", "--clusters-fname", dest="ifn_clusters", help="Clusters files")

    options = parser.parse_args()

    original_spectrus = (options.ifn_pdb.find("-labels.dat") != -1)
    #options = vars(options) # conversion to dictionary ... if {} needed
    vmd_file_creator = Vmd_file_creator(options)
    vmd_file_creator.run()
