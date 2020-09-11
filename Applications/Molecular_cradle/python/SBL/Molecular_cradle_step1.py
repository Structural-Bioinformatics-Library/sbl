#!/usr/bin/python

#####################################MODULES####################################
import re  #regular expressions
import sys #misc system
import os
import pandas as pd
import shutil #python 3
#import distutils.spawn #python 2

from SBL import Molecular_cradle_utils_distance
from Molecular_cradle_utils_distance import *
from SBL import Molecular_cradle_utils_dendogram
from Molecular_cradle_utils_dendogram import *

# Parameters for step 1
#i################################################################################

class Cradle_step1_options(object):

    def __init__(self, idir, csv_file_info, exe_type, cluster_file, workflow, linkage, verbose):
        self.m_idir = idir
        self.m_csv_file_info = csv_file_info
        self.m_exe_type = exe_type
        self.m_cluster_file = cluster_file
        self.m_worflow = workflow
        self.m_linkage = linkage
        self.m_verbose = verbose


# Step 1
#i################################################################################
##\sbl_add_package_main_class{Molecular_cradle, SBL::Molecular_cradle_step1::Cradle_step1,
##                            Compute distances (lRMSD or RMSDcomb) for given pdb files and perform a hierarchical clustering.,
##                            Compute distances (lRMSD or RMSDcomb) for given pdb files and perform a hierarchical clustering.
##                       }
class Cradle_step1:

    def __init__(self, cradle_step1_options):
        self.m_options = cradle_step1_options

        # map for spec files
        self.spec_per_protein = {}

        # list domains
        self.domains = []

        # regular expression domains (folder-name)(/)(protein-name)(_)(rmsd-type)(_)((sub)domain)(_)(chain-id)(.spec)
        self.re_domains = re.compile('(\w+)(/)(\w+)(_)(\w+)(_)(\w+)(_)(\w+)(.spec)')

    # retrieve specfile name per protein, store it in a dictionary (self.spec_per_protein) and get studied (sub)domain name in specfile name
    # Input : None, find needed files from ls command (which is all the spec file in self.m_options.m_idir)
    # Output : self.spec_per_protein = {'Protein name': {'chain': [specfile]}}
    def get_spect_files(self):
        ls_cmd = 'find %s -type f -name "*.spec"' % self.m_options.m_idir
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


    # Find all pdb files in the input folder and list it
    # Input : self.m_options.m_idir input data folder
    # Output : list containing all the pdb files in the data input folder
    def load_pdb_files(self, idir):
        if not os.path.exists(self.m_options.m_idir):
            sys.exit ( "Directory does not exist" )
        ls_cmd = 'find %s -type f -name "*.pdb"' % self.m_options.m_idir
        files = os.popen(ls_cmd).readlines()
        files.sort() #needed so the Matrix_processor build a symmetric matrix
        return files


    # Build a dataframe from the info file
    # Input : self.m_options.m_csv_file_info
    # Output : self.m_options.m_csv_file_info as pandas dataframe
    def get_pdb_info(self):
        df = pd.read_csv(self.m_options.m_csv_file_info, sep =';') # /!\ doesn't work if wrong seperator or if there are ' '
        return df


    def process(self):
        initial_path = os.getcwd()
        files = self.load_pdb_files(self.m_options.m_idir)
        files.sort()
        z = 0
        # Iteration over specfile/domain
        while z < len(self.domains):
            if self.m_options.m_worflow in ['both', 'computation']:
                # Compute distances for every subdomain
                step_distance_1_options = Cradle_utils_distance_options(initial_path, self.domains[z], files, self.spec_files, self.info_pdb, self.m_options.m_exe_type, self.m_options.m_verbose)
                step_distance_1 = Distance_calculator(step_distance_1_options)
                step_distance_1.run()
                if self.m_options.m_worflow == 'both':
                # and draw associated dendogram
                    step2_analysis_dendogram_builder_options = Cradle_utils_dendogram_options(self.domains[z], self.m_options.m_cluster_file, self.m_options.m_linkage, self.m_options.m_verbose, 'no')
                    step2_analysis_dendogram_builder = Dendogram_processor(step2_analysis_dendogram_builder_options)
                    step2_analysis_dendogram_builder.run()
            elif self.m_options.m_worflow == "analysis":
                # and draw associated dendogram
                step2_analysis_dendogram_builder_options = Cradle_utils_dendogram_options(self.domains[z], self.m_options.m_cluster_file, self.m_options.m_linkage, self.m_options.m_verbose, 'no')
                step2_analysis_dendogram_builder = Dendogram_processor(step2_analysis_dendogram_builder_options)
                step2_analysis_dendogram_builder.run()
            z = z + 1


    def run(self):
        if self.m_options.m_verbose >= 1:
            print('Identifying specfile...')
        ls_cmd = 'find %s -type f -name "*.spec"' % self.m_options.m_idir
        spec_files_from_ls = os.popen(ls_cmd).readlines()
        self.spec_files = [spec[:-1] for spec in spec_files_from_ls]
        self.get_spect_files()
        if self.m_options.m_verbose >= 1:
            print('Specfile identification complete.')
            print('Read database information...')
        self.info_pdb = self.get_pdb_info()
        if self.m_options.m_verbose >= 1:
            print('Database information processing complete.')
        self.process()
