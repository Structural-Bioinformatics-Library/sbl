#!/usr/bin/python

#####################################MODULES####################################
import re  #regular expressions
import sys #misc system
import os
import pandas as pd
import shutil #python 3
#import distutils.spawn #python 2
from multiprocessing import Pool

from SBL import Molecular_cradle_step2_1
from Molecular_cradle_step2_1 import *
from SBL import Molecular_cradle_step2_selected
from Molecular_cradle_step2_selected import *

# Parameters for step 2
#i################################################################################

class Cradle_step2_options(object):

    def __init__(self, pdbdir, specdir, csv_file_info, exe_type, cluster_file, label_coord, workflow, linkage, verbose):
        self.m_pdbdir = pdbdir
        self.m_specdir = specdir
        self.m_csv_file_info = csv_file_info
        self.m_exe_type = exe_type
        self.m_cluster_file = cluster_file
        self.m_label_coord = label_coord
        self.m_worflow = workflow
        self.m_linkage = linkage
        self.m_verbose = verbose


# Step 2
#i################################################################################
##\sbl_add_package_main_class{Molecular_cradle, SBL::Molecular_cradle_step2::Cradle_step2,
##                            Get subdomain average Mean displacement\, compute distances (lRMSD or RMSDcomb) for given pdb files with different spec files\, and perform a hierarchical clustering.,
##                            Get subdomain average Mean displacement\, compute distances (lRMSD or RMSDcomb) for given pdb files with different spec files\, and perform a hierarchical clustering.
##                       }
class Cradle_step2:

    def __init__(self, cradle_step1_options):
        self.m_options = cradle_step1_options

        # map for spec files
        self.spec_per_protein = {}

        # list domains
        self.domains = []

        # regular expression domains (folder-name)(/)(protein-name)(_)(rmsd-type)(_)((sub)domain)(_)(chain-id)(.spec)
        self.re_domains = re.compile('(\w+)(/)(\w+)(_)(\w+)(_)(\w+)(_)(\w+)(.spec)')

        # we want to retreive just the pdb id from the path
        self.re_pdb_info = re.compile("(/)(\w\w\w\w)(.pdb)")

    # retrieve specfile name per protein, store it in a dictionary (self.spec_per_protein) and get studied (sub)domain name in specfile name
    # Input : self.m_options.m_specdir
    # Output : self.spec_per_protein = {'Protein name': {'chain': [specfile]}}
    def get_spect_files(self):
        ls_cmd = 'find %s -type f -name "*.spec"' % self.m_options.m_specdir
        spec_files = os.popen(ls_cmd).readlines()
        for spec_file in spec_files:
            rem = self.re_domains.search(spec_file)
            if rem:
                domain = rem.group(5) + rem.group(6) + rem.group(7) # group together rmsd-type and (sub)domain name
                protein_name = rem.group(3).upper()
                # add information in list and dictionary if missing
                if domain not in self.domains:
                    self.domains.append(domain)
                if protein_name not in self.spec_per_protein:
                    chains_in_spec = {rem.group(9): [spec_file[:-1]]}
                    self.spec_per_protein[protein_name]= chains_in_spec
                elif rem.group(9) not in self.spec_per_protein[protein_name]:
                    self.spec_per_protein[protein_name][rem.group(9)] = [spec_file[:-1]]
                else:
                    self.spec_per_protein[protein_name][rem.group(9)].append(spec_file[:-1])
            else:
                sys.exit('Specification file name not correct (%s)' % spec_file)
        return spec_files


    # Find all pdb fils in the input folder and list it
    # Input : find all the input pdb files (self.m_options.m_pdbdir)
    # Output : list containing all the pdb files in the data input folder
    def load_pdb_files(self, path):
        if not os.path.exists(path):
            sys.exit ( "Directory does not exist" )
        ls_cmd = 'find %s -type f -name "*.pdb"' % path
        files = os.popen(ls_cmd).readlines()
        files.sort() #needed so the Matrix_processor build a symmetric matrix
        return files

    # Build a dataframe from the info file
    # Input : self.m_options.m_csv_file_info
    # Output : self.m_options.m_csv_file_info as pandas dataframe
    def get_pdb_info(self):
        df = pd.read_csv(self.m_options.m_csv_file_info, sep =';') # /!\ doesn't work if wrong seperator or if there are ' '
        return df

    def run(self):
        # Initialize input files
        if self.m_options.m_verbose >= 1:
            print('Identifying specfile...')
        self.specfiles = self.get_spect_files()
        if self.m_options.m_verbose >= 1:
            print('Specfile identification complete.')
        if self.m_options.m_verbose >= 1:
            print('Identifying pdbfile...')
        self.files = self.load_pdb_files(self.m_options.m_pdbdir)
        if self.m_options.m_verbose >= 1:
            print('PDB identification complete.')
            print('Read database information...')
        self.info_pdb = self.get_pdb_info()


        # First RMSDc computation
        if len(self.domains) > 1:
            sys.exit('Too many type of specfile were specified (%s). Only 1 is expected for this step.' % (self.domains))

       # lrmsd all subdomains, and then selection of dynamic subdomains
        step2_1_options = Cradle_step2_1_options(self.files, self.domains[0], self.m_options.m_specdir, self.info_pdb, self.m_options.m_exe_type, self.m_options.m_verbose, self.m_options.m_cluster_file, self.m_options.m_label_coord, self.m_options.m_linkage)
        step2_1 = Cradle_step2_1(step2_1_options)
        step2_1.run()

        ################

        # lrmsd of dynamic subdomains, selection of correct clusters
        step2_2_options = Cradle_step2_selected_options(self.files, self.domains[0], self.info_pdb, self.m_options.m_exe_type, self.m_options.m_linkage, self.m_options.m_verbose, self.m_options.m_cluster_file, self.m_options.m_label_coord, self.specfiles, 2)
        step2_2 = Cradle_step2_selected(step2_2_options)
        step2_2.run()


        ################

        #rmsdcomb of all combination of selected as "correct" subdomains

        step2_3_options = Cradle_step2_selected_options(self.files, self.domains[0], self.info_pdb, self.m_options.m_exe_type, self.m_options.m_linkage, self.m_options.m_verbose, self.m_options.m_cluster_file, self.m_options.m_label_coord, self.specfiles, 3)
        step2_3 = Cradle_step2_selected(step2_3_options)
        step2_3.run()
