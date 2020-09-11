#!/usr/bin/python

#####################################MODULES####################################
import re  #regular expressions
import sys #misc system
import os
import pandas as pd
import shutil #python 3
#import distutils.spawn #python 2
from multiprocessing import Pool


# # Parameters for Distance Calculator
#i################################################################################

class Cradle_utils_distance_options(object):

    def __init__(self, path, domain, pdbfiles, specfiles, info_pdb, exe_type, verbose):
        self.m_path = path
        self.m_domain = domain
        self.m_pdbfiles = pdbfiles
        self.m_specfiles = specfiles
        self.m_info_pdb = info_pdb
        self.m_exe_type = exe_type
        self.m_verbose = verbose


#i################################################################################
# Class Distance calculator
# * Input: a directory containing the result of all N(N-1)/2 pairwise comparisons
# * Output: a matrix N x N of all distances between monomers
#i################################################################################
##\sbl_add_package_main_class{Molecular_cradle, SBL::Molecular_cradle_utils_distance::Distance_calculator,
##                            Compute distances (lRMSD or RMSDcom) for given pdb files following given spec files.,
##                            Compute distances (lRMSD or RMSDcom) for given pdb files following given spec files.
##                       }
class Distance_calculator:

    def __init__(self, cradle_utils_distance_options):
        self.m_options = cradle_utils_distance_options

        # map for spec files
        self.spec_per_protein = {}

        # regular expression domains (folder-name)(/)(protein-name)(_)(rmsd-type)(_)((sub)domain)(_)(chain-id)(.spec)
        self.re_domains = re.compile('(\w+)(/)(\w+)(_)(\w+)(_)(\w+)(_)(\w+)(.spec)')

        # we want to retreive just the pdb id from the path
        self.re_pdb_info = re.compile("(/)(\w\w\w\w)(.pdb)")

    # retrieve specfile name per protein, store it in a dictionary (self.spec_per_protein) and get studied (sub)domain name in specfile name.
    # Input: list of specfiles
    # Output: spec_per_protein (dict {'Protein-name':{'Chain': [specfile]}})
    def get_spect_files(self):
        for spec_file in self.m_options.m_specfiles:
            rem = self.re_domains.search(spec_file)
            if rem:
                protein_name = rem.group(3).upper()
                if protein_name not in self.spec_per_protein:
                    chains_in_spec = {rem.group(9): [spec_file]}
                    self.spec_per_protein[protein_name]= chains_in_spec
                elif rem.group(9) not in self.spec_per_protein[protein_name]:
                    self.spec_per_protein[protein_name][rem.group(9)] = [spec_file]
                elif spec_file not in self.spec_per_protein[protein_name][rem.group(9)]:
                    self.spec_per_protein[protein_name][rem.group(9)].append(spec_file)
            else:
                sys.exit('Specification file name not correct (%s)' % spec_file)

    # find which specfile must be used for the used pdb file in the command.
    # Input : protein name, chain id, domain
    # Output : specfilename to use
    def get_labels_spec_for_chain(self, protein, chain, domain):
        if protein.upper() not in self.spec_per_protein:
            sys.exit('The name of your protein in the spec filename (%s) is not in your csv input data file. Make sure to correctly name your spec file or check the content of your input data csv file.' % protein)
        for files in self.spec_per_protein[protein.upper()][chain]:
            rem =  self.re_domains.search(files)
            if rem:
                domain_value = rem.group(5) + rem.group(6) + rem.group(7)
                if domain_value == domain: # to find the right file
                    spec_to_use = files
        return spec_to_use

    # Get information in the dataframe built in get_pdb_info()
    # Input : pdb file name
    # Output : pdbname, protein name, chains id for that specifique file
    def get_pdbid(self, pdb):
        re_name = self.re_pdb_info.search(pdb)
        pdbname = re_name.group(2)
        if pdbname in list(self.m_options.m_info_pdb['pdb']):
            index = self.m_options.m_info_pdb.loc[self.m_options.m_info_pdb['pdb'] == pdbname].index.item()
            protein_name = self.m_options.m_info_pdb.loc[self.m_options.m_info_pdb['pdb'] == pdbname, 'protein'].iloc[0].upper()
            chains = self.m_options.m_info_pdb.loc[self.m_options.m_info_pdb['pdb'] == pdbname, 'chains'].iloc[0]
            return pdbname, protein_name, chains
        else:
            print('Input Error: PDB %s was not specified in input file: \n%s\n Please, add the missing pdb or correct your input file, and start over again.' % (pdbname, self.m_options.m_info_pdb))
            sys.exit()

    # prepare the command line to compare the chain of f and g in chain configs ccA_f and ccA_g
    # Input : all informations related to the compared files (file, pdbname, chain id, specfile)
    # Output :  command to launch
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

    # get information needed for a run from filename and get_pdbid(). Returns a tuple with (path in which the data will be stored, first filename, first pdbname, first chain_id, first specfile, second filename, second pdbname, second chain_id, second specfile and protein type)
    # Input : filename of the compared pdbfiles and compared domain
    # Output : all needed information for the exe per file (filename, pdbname, chain id, specfile)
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
        print(self.m_options.m_domain)
        newpath = '%s' % self.m_options.m_domain

        # Start distance computation
        # Check if folder exist in order to avoid overwriting existing data
        if not os.path.exists(newpath):
            os.makedirs(newpath)
        else:
            print('This folder already exist.')
            sys.exit()

        # get needed information for every file before running exe
        self.all_needed_info = []
        for i in range(0, len(self.m_options.m_pdbfiles)):
            f = self.m_options.m_pdbfiles[i][:-1] # [:-1] in order to remove '\n'
            for j in range(i, len(self.m_options.m_pdbfiles)):
                g = self.m_options.m_pdbfiles[j][:-1] # [:-1] in order to remove '\n'
                info_proteins = self.prep_run_info(newpath, f, g, self.m_options.m_domain)

        if self.m_options.m_verbose >= 1:
            print('Start pairwise distance computation for %s' % self.m_options.m_domain)
        pool = Pool()
        cmd_cc = pool.map(self.prep_run_cmd_for_two_chains, self.all_needed_info) # launch exe in parallel
        if self.m_options.m_verbose >= 1:
            print('Computation for %s done.' % self.m_options.m_domain)

    def run(self):
        if self.m_options.m_verbose >= 1:
            print('Map specfile to use...')
        self.get_spect_files()
        self.process()
