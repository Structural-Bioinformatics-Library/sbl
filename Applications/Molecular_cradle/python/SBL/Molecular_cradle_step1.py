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
class Cradle_step1:

    def __init__(self, cradle_step1_options):
        self.m_options = cradle_step1_options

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

    # retrieve specfile name per protein, store it in a dictionary (self.spec_per_protein) and get studied (sub)domain name in specfile name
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

    # find which specfile must be used for the used pdb file in the command.
    def get_labels_spec_for_chain(self, protein, chain, domain):
        for spec_filename in self.spec_per_protein[protein.upper()][chain]:
            rem =  self.re_domains.search(spec_filename)
            if rem:
                domain_value = rem.group(5) + rem.group(6) + rem.group(7)
                if domain_value == domain: # to find the right file
                    spec_to_use = spec_filename
                    break
        return spec_to_use

    # Build a dataframe from the info file
    def get_pdb_info(self):
        df = pd.read_csv(self.m_options.m_csv_file_info, sep =';') # /!\ doesn't work if wrong seperator or if there are ' '
        return df
    
    # Get information in the dataframe built in get_pdb_info()
    def get_pdbid(self, pdb):
        re_name = self.re_pdb_info.search(pdb)
        pdbname = re_name.group(2)
        if pdbname in list(self.info_pdb['pdb']):
            index = self.info_pdb.loc[self.info_pdb['pdb'] == pdbname].index.item() 
            protein_name = self.info_pdb.loc[self.info_pdb['pdb'] == pdbname, 'protein'].iloc[0].upper()
            chains = self.info_pdb.loc[self.info_pdb['pdb'] == pdbname, 'chains'].iloc[0]
            return pdbname, protein_name, chains
        else:
            print('Input Error: PDB %s was not specified in input file "%s". Please, add the missing pdb, and start over again.' % (pdbname, self.m_options.m_csv_file_info))
            sys.exit()
            

    # Find all pdb fils in the input folder and list it
    def load_pdb_files(self, idir):
        if not os.path.exists(self.m_options.m_idir):
            sys.exit ( "Directory does not exist" )
        ls_cmd = 'find %s -type f -name "*.pdb"' % self.m_options.m_idir
        files = os.popen(ls_cmd).readlines()
        files.sort() #needed so the Matrix_loader build a symmetric matrix
        return files

    # prepare the command line to compare the chain of f and g in chain configs ccA_f and ccA_g
    def prep_run_cmd_for_two_chains(self, infos):
        #unpack all needed informations from tuple infos.
        path, f, pdbname_f, chain_f, spec_f, g, pdbname_g, chain_g, spec_g, protein_type = infos
        # we create the command line for sbl-lrmsd-flexible-proteins.exe
        output_name = "-o%s/%s_%s_vs_%s_%s" % (path, pdbname_f, chain_f, pdbname_g, chain_g)
        # executable
        if protein_type == 'same':
            exe_sbl = shutil.which("sbl-rmsd-flexible-conformations.exe") #python3
            if not exe_sbl:
                sys.exit("Exe not found")
        else:
            exe_sbl = shutil.which("sbl-rmsd-flexible-proteins-%s.exe" % self.m_options.m_exe_type) #python3
            if not exe_sbl:
                sys.exit("Exe not found")
        cmd_arg = [exe_sbl, '--pdb-file', f, '--domain-labels', spec_f, '--chains', chain_f, '--pdb-file', g, '--domain-labels', spec_g, '--chains', chain_g, '--allow-incomplete-chains', '-p', '3', output_name]
        cmd = ' '.join(cmd_arg)
        os.system(cmd)
        if self.m_options.m_verbose == 2:
            print(cmd)

    # launch Molecular_cradle_utils_dendogram
    def analysis(self, path, cluster, linkage, verbose):
        step1_analysis_dendogram_builder_options = Cradle_utils_dendogram_options(path, cluster, linkage, verbose)
        step1_analysis_dendogram_builder = Dendogram_loader(step1_analysis_dendogram_builder_options)
        step1_analysis_dendogram_builder.run()

    # get information needed for a run from filename and get_pdbid(). Returns a tuple with (path in which the data will be stored, first filename, first pdbname, first chain_id, first specfile, second filename, second pdbname, second chain_id, second specfile and protein type)
    def prep_run_info(self, path, filename_f, filename_g, domain):
        input_info_protein_f = self.get_pdbid(filename_f)
        input_info_protein_g = self.get_pdbid(filename_g)
        if input_info_protein_f[1] == input_info_protein_g[1]:
            protein_type = 'same'
        else:
            protein_type = 'different'        
        for chain_id_f in input_info_protein_f[2]:
            specfile_f = self.get_labels_spec_for_chain(input_info_protein_f[1], chain_id_f, domain)
            for chain_id_g in input_info_protein_g[2]:
                specfile_g = self.get_labels_spec_for_chain(input_info_protein_g[1], chain_id_g, domain)

                self.all_needed_info.append((path, filename_f, input_info_protein_f[0],chain_id_f, specfile_f, filename_g, input_info_protein_g[0], chain_id_g, specfile_g, protein_type))
        

    def process(self):
        initial_path = os.getcwd()
        files = self.load_pdb_files(self.m_options.m_idir)
        files.sort()
        z = 0
        # Iteration over specfile/domain
        while z < len(self.domains):
            print(self.domains[z])
            newpath = '%s' % self.domains[z]
            
            if self.m_options.m_worflow in ['both', 'computation']: 
            # Start distance computation
            # Check if folder exist in order to avoid overwriting existing data
                if not os.path.exists(newpath):
                    os.makedirs(newpath)
                else:
                    print('This folder already exist.')
                    sys.exit()                
                
                # get needed information for every file before running exe
                self.all_needed_info = []
                for i in range(0, len(files)):
                    f = files[i][:-1] # [:-1] in order to remove '\n'
                    for j in range(i, len(files)):
                        g = files[j][:-1] # [:-1] in order to remove '\n'
                        info_proteins = self.prep_run_info(newpath, f, g, self.domains[z])
                
                if self.m_options.m_verbose >= 1:
                    print('Start pairwise distance computation for %s' % self.domains[z])
                pool = Pool()
                cmd_cc = pool.map(self.prep_run_cmd_for_two_chains, self.all_needed_info) # launch exe in parallel
                if self.m_options.m_verbose >= 1:
                    print('Computation for %s done.' % self.domains[z])
                                
                if self.m_options.m_worflow == 'both':
                    self.analysis(newpath, self.m_options.m_cluster_file, self.m_options.m_linkage, self.m_options.m_verbose)

            elif self.m_options.m_worflow == "analysis":
                self.analysis(newpath, self.m_options.m_cluster_file, self.m_options.m_linkage, self.m_options.m_verbose)                
            
            os.chdir(initial_path)
            z = z + 1


    def run(self):
        if self.m_options.m_verbose >= 1:
            print('Identifying specfile...')
        self.get_spect_files()
        if self.m_options.m_verbose >= 1:
            print('Specfile identification complete.')
            print('Read database information...')
        self.info_pdb = self.get_pdb_info()
        self.process()
