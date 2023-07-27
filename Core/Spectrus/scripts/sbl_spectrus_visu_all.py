#! /usr/bin/python3

from sbl_spectrus_visu import Vmd_file_creator
import os
import re  #regular expressions
import argparse

if __name__=="__main__":
        parser = argparse.ArgumentParser(description='My parser')

        parser.add_argument("-f", "--pdb-fname",      dest="ifn_pdb",      help="PDB file of the model")
        parser.add_argument("-c", "--clusters-dir", dest="dirn_clusters", help="Clusters directory")

        options = parser.parse_args()

        if not os.path.isdir(options.dirn_clusters):
            print("dirn_clusters must be a directory")
            exit()
        
        for f in os.listdir(options.dirn_clusters) :
            if (os.path.isfile(f)):
                if (re.match("subdivision_in_\w*_domains-labels.dat",f)):
                    options.ifn_clusters = f
                    vmd_file_creator = Vmd_file_creator(options, True)
                    vmd_file_creator.run()
                if (re.match("cluster_\w*_\w*.txt",f)):
                    options.ifn_clusters = f
                    vmd_file_creator = Vmd_file_creator(options, False)
                    vmd_file_creator.run()

                
        
