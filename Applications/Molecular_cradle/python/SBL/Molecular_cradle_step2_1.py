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
from SBL import Molecular_cradle_utils_label_selection
from Molecular_cradle_utils_label_selection import *


# Parameters for step 2_1
#i################################################################################

class Cradle_step2_1_options(object):

    def __init__(self, files, domain, pdbdir, specdir, info_pdb, exe_type, verbose, cluster_file, label_coord):
        self.m_files = files
        self.m_domain = domain
        self.m_pdbdir = pdbdir
        self.m_specdir = specdir
        self.m_info_pdb = info_pdb
        self.m_exe_type = exe_type
        #self.m_cluster_file = cluster_file
        #self.m_worflow = workflow
        #self.m_linkage = linkage
        self.m_verbose = verbose
        self.m_cluster_file = cluster_file
        self.m_label_coord = label_coord


# Step 2_1
#i################################################################################
class Cradle_step2_1:

    def __init__(self, cradle_step2_1_options):
        self.m_options = cradle_step2_1_options

        # my home dir
        self.homedir = os.path.expanduser('~')

        # map for spec files
        self.spec_per_protein = {}

        # list domains
        self.domains = []

        # regular expression domains (folder-name)(/)(protein-name)(_)(rmsd-type)(_)((sub)domain)(_)(chain-id)(.spec)
        self.re_domains = re.compile('(\w+)(/)(\w+)(_)(\w+)(_)(\w+)(_)(\w+)(.spec)')

        # we want to retreive just the pdb id from the path
        self.re_pdb_info = re.compile("(/)(\w\w\w\w)(.pdb)")


    # get information needed for a run from filename and get_pdbid(). Returns a tuple with (path in which the data will be stored, first filename, first pdbname, first chain_id, first specfile, second filename, second pdbname, second chain_id, second specfile and protein type)
    def prep_run_info(self, path, filename_f, filename_g, domain):
        input_info_protein_f = self.get_pdbid(filename_f)
        input_info_protein_g = self.get_pdbid(filename_g)
        if input_info_protein_f[1] == input_info_protein_g[1]:
            protein_type = 'same'
        else:
            protein_type = 'different'        
        for chain_id_f in input_info_protein_f[2]:
            specfile_f = step1.get_labels_spec_for_chain(input_info_protein_f[1], chain_id_f, domain)
            for chain_id_g in input_info_protein_g[2]:
                specfile_g = step1.get_labels_spec_for_chain(input_info_protein_g[1], chain_id_g, domain)

                self.all_needed_info.append((path, filename_f, input_info_protein_f[0],chain_id_f, specfile_f, filename_g, input_info_protein_g[0], chain_id_g, specfile_g, protein_type))

    def run(self):
        initial_path = os.getcwd()
        files = self.m_options.m_files
        
        ls_cmd = 'find %s -type f -name "*.spec"' % self.m_options.m_specdir
        spec_files = os.popen(ls_cmd).readlines()
        
        
        # Compute distances for every subdomain
        step_distance_1_options = Cradle_utils_distance_options(initial_path, self.m_options.m_domain, self.m_options.m_pdbdir, files, spec_files, self.m_options.m_specdir, self.m_options.m_info_pdb, self.m_options.m_exe_type, self.m_options.m_verbose)
        step_distance_1 = Distance_calculator(step_distance_1_options)
        step_distance_1.run()
#TODO add dendogram
        
        newpath = os.path.join(initial_path, self.m_options.m_domain)
        #print(newpath)
        #sys.exit()
        # Select dynamic subdomains
        step_selection_1_options = Cradle_utils_label_selection_options(newpath, self.m_options.m_files, self.m_options.m_info_pdb, self.m_options.m_cluster_file, self.m_options.m_label_coord)
        step_selection_1 = Label_selector(step_selection_1_options)
        step_selection_1.run()
        

        
