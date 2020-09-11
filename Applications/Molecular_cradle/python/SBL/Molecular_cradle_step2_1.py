#!/usr/bin/python

#####################################MODULES####################################
import re  #regular expressions
import sys #misc system
import os
import pandas as pd
import shutil #python 3
#import distutils.spawn #python 2
from os.path import expanduser # Accessing environment variable
from multiprocessing import Pool

from SBL import Molecular_cradle_utils_distance
from Molecular_cradle_utils_distance import *
from SBL import Molecular_cradle_utils_dendogram
from Molecular_cradle_utils_dendogram import *
from SBL import Molecular_cradle_utils_label_selection
from Molecular_cradle_utils_label_selection import *


# Parameters for step 2_1
#i################################################################################

class Cradle_step2_1_options(object):

    #def __init__(self, files, domain, pdbdir, specdir, info_pdb, exe_type, verbose, cluster_file, label_coord, linkage):
    def __init__(self, files, domain, specdir, info_pdb, exe_type, verbose, cluster_file, label_coord, linkage):
        self.m_files = files
        self.m_domain = domain
        self.m_specdir = specdir
        self.m_info_pdb = info_pdb
        self.m_exe_type = exe_type
        self.m_linkage = linkage
        self.m_verbose = verbose
        self.m_cluster_file = cluster_file
        self.m_label_coord = label_coord


# Step 2_1
#i################################################################################
class Cradle_step2_1:

    def __init__(self, cradle_step2_1_options):
        self.m_options = cradle_step2_1_options

        # map for spec files
        self.spec_per_protein = {}

        # list domains
        self.domains = []

        # regular expression domains (folder-name)(/)(protein-name)(_)(rmsd-type)(_)((sub)domain)(_)(chain-id)(.spec)
        self.re_domains = re.compile('(\w+)(/)(\w+)(_)(\w+)(_)(\w+)(_)(\w+)(.spec)')

        # we want to retreive just the pdb id from the path
        self.re_pdb_info = re.compile("(/)(\w\w\w\w)(.pdb)")


    def run(self):
        initial_path = os.getcwd()
        files = self.m_options.m_files
        
        ls_cmd = 'find %s -type f -name "*.spec"' % self.m_options.m_specdir
        spec_files_from_ls = os.popen(ls_cmd).readlines()
        spec_files = [spec[:-1] for spec in spec_files_from_ls] # to remove '\n' from the end of every specfile in the list obtained with ls

        # Compute distances for every subdomain
        step_distance_1_options = Cradle_utils_distance_options(initial_path, self.m_options.m_domain, files, spec_files, self.m_options.m_info_pdb, self.m_options.m_exe_type, self.m_options.m_verbose)
        step_distance_1 = Distance_calculator(step_distance_1_options)
        step_distance_1.run()
        # and draw associated dendogram
        step2_analysis_dendogram_builder_options = Cradle_utils_dendogram_options(self.m_options.m_domain, self.m_options.m_cluster_file , self.m_options.m_linkage, self.m_options.m_verbose, 'no')
        step2_analysis_dendogram_builder = Dendogram_processor(step2_analysis_dendogram_builder_options)
        step2_analysis_dendogram_builder.run()
        

        newpath = os.path.join(initial_path, self.m_options.m_domain)
        
        # Select dynamic subdomains
        step_selection_1_options = Cradle_utils_label_selection_options(newpath, self.m_options.m_files, self.m_options.m_info_pdb, self.m_options.m_cluster_file, self.m_options.m_label_coord)
        step_selection_1 = Label_selector(step_selection_1_options)
        step_selection_1.run()
        

        
