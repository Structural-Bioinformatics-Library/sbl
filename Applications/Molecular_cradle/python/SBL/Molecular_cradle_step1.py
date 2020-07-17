#!/usr/bin/python

#####################################MODULES####################################
import re  #regular expressions
import sys #misc system
import os
import pandas as pd
import shutil #python 3
#import distutils.spawn #python 2
from os.path import expanduser # Accessing environment variable

from SBL import Molecular_cradle_utils_dendogram
from Molecular_cradle_utils_dendogram import *

# Parameters for step 1
#i################################################################################

class Cradle_step1_options(object):

    #def __init__(self, idir, edir, csv_file_info, exe_type):
    #def __init__(self, idir, csv_file_info, exe_type, cluster_file):
    def __init__(self, idir, csv_file_info, exe_type, cluster_file, workflow, linkage):
        self.m_idir = idir
        self.m_csv_file_info = csv_file_info
        self.m_exe_type = exe_type
        self.m_cluster_file = cluster_file
        self.m_worflow = workflow
        self.m_linkage = linkage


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

        # regular expression domains
        self.re_domains = re.compile('(\w+)(/)(\w+)(_)(\w+)(_)(\w+)(_)(\w+)(.spec)')

        # we want to retreive just the pdb id from the path
        self.re_pdb_info = re.compile("(/)(\w\w\w\w)(.pdb)")

    # recupere les noms des fichiers spec par protein, les stock dans un dictionnaire (self.spec_per_protein) et recupere les noms des domaines etudies dans le nom des fichiers spec.
    def get_spect_files(self): #TODO maybe add something to controle case of protein name? such as upper()/lower() every time protein name is needed
        ls_cmd = 'find %s -type f -name "*.spec"' % self.m_options.m_idir # self.m_idir #self.options.idir
        spec_files = os.popen(ls_cmd).readlines()
        for spec_file in spec_files:
            rem = self.re_domains.search(spec_file)
            if rem:
                domain = rem.group(5) + rem.group(6) + rem.group(7)
                protein_name = rem.group(3).upper()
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

    def get_labels_spec_for_chain(self, protein, chain, domain):
        for spec_filename in self.spec_per_protein[protein.upper()][chain]:
            rem =  self.re_domains.search(spec_filename)
            if rem:
                domain_value = rem.group(5) + rem.group(6) + rem.group(7)
                if domain_value == domain: # to find the right file
                    spec_to_use = spec_filename
                    break
        return spec_to_use

    def get_pdb_info(self):
        df = pd.read_csv(self.m_options.m_csv_file_info, sep =';') # /!\ doesn't work if wrong seperator or if there are ' '
        return df

    def get_pdbid(self, pdb):
        re_name = self.re_pdb_info.search(pdb)
        pdbname = re_name.group(2)
#        df = pd.read_csv(self.m_options.m_csv_file_info, sep =';') # /!\ doesn't work if wrong seperator or if there are ' '
#        index = df.loc[df['pdb'] == pdbname].index.item() #TODO ajouter un check pour au cas ou le pdb n'est pas dans le tableau
#        protein_name = df.loc[df['pdb'] == pdbname, 'protein'].iloc[0].upper()
#        chains = df.loc[df['pdb'] == pdbname, 'chains'].iloc[0]
        index = self.info_pdb.loc[self.info_pdb['pdb'] == pdbname].index.item() #TODO ajouter un check pour au cas ou le pdb n'est pas dans le tableau
        protein_name = self.info_pdb.loc[self.info_pdb['pdb'] == pdbname, 'protein'].iloc[0].upper()
        chains = self.info_pdb.loc[self.info_pdb['pdb'] == pdbname, 'chains'].iloc[0]
        return pdbname, protein_name, chains


    def load_pdb_files(self, idir):
        if not os.path.exists(self.m_options.m_idir):
            sys.exit ( "Directory does not exist" )
        ls_cmd = 'find %s -type f -name "*.pdb"' % self.m_options.m_idir
        files = os.popen(ls_cmd).readlines()
        files.sort() #needed so the Matrix_loader build a symmetric matrix
        return files

    # prepare the command line to compare the chains of f and g in chain configs  ccABE_f and ccABE_g
    def prep_run_cmd_for_two_chains(self, path, f, g, spec_f, spec_g, chain_f, chain_g, pdbname_f, pdbname_g, protein_type):
        # we create the command line for sbl-lrmsd-flexible-proteins.exe
        output_name = "-o%s_%s_vs_%s_%s" % (pdbname_f, chain_f, pdbname_g, chain_g)
        output_name = "-o%s/%s_%s_vs_%s_%s" % (path, pdbname_f, chain_f, pdbname_g, chain_g)
        # executable
        if protein_type == 'same':
#            exe_sbl = distutils.spawn.find_executable("sbl-structural-motifs-chains-conformations.exe") #python2
            exe_sbl = shutil.which("sbl-rmsd-flexible-conformations.exe") #python3
            if not exe_sbl:
                sys.exit("Exe not found")
        else:
#            exe_sbl = distutils.spawn.find_executable("sbl-rmsd-flexible-proteins-%s.exe" % (self.options.edir, self.options.exe)) #python2
            exe_sbl = shutil.which("sbl-rmsd-flexible-proteins-%s.exe" % self.m_options.m_exe_type) #python3
            if not exe_sbl:
                sys.exit("Exe not found")
        cmd_arg = [exe_sbl, '--pdb-file', f, '--domain-labels', spec_f, '--chains', chain_f, '--pdb-file', g, '--domain-labels', spec_g, '--chains', chain_g, '--allow-incomplete-chains', '-p', '3', output_name]
        cmd = ' '.join(cmd_arg)
        os.system(cmd)
        print(cmd)


    def analysis(self, path, cluster, linkage):
        step1_analysis_dendogram_builder_options = Cradle_utils_dendogram_options(path, cluster, linkage)
        step1_analysis_dendogram_builder = Dendogram_loader(step1_analysis_dendogram_builder_options)
        step1_analysis_dendogram_builder.run()
        


    def process(self):
        initial_path = os.getcwd()
        files = self.load_pdb_files(self.m_options.m_idir)
        files.sort()
        #for filename in files:
        z = 0
        # Iteration over specfile/domain
        while z < len(self.domains):
            print(self.domains[z])
            newpath = '%s' % self.domains[z]
            if self.m_options.m_worflow in ['both', 'computation']: 
                if not os.path.exists(newpath):
                    os.makedirs(newpath)
                else:
                    print('This folder already exist.')
                    sys.exit()
                #os.chdir(newpath)
                
                print('Start pairwise distance computation for %s' % self.domains[z])
                for i in range(0, len(files)): #TODO paralleliser
                #for i in range(0, 2):#len(files)): #TODO paralleliser
                    f = files[i][:-1] # [:-1] in order to remove '\n'
                    pdbname_f = self.get_pdbid(f)[0]
                    protein_name_f = self.get_pdbid(f)[1]
                    chains_f = self.get_pdbid(f)[2]
                    for chain_f in chains_f:
                        spec_f = self.get_labels_spec_for_chain(protein_name_f, chain_f, self.domains[z])
                        for j in range(i, len(files)):
                        #for j in range(i, 2):
                            g = files[j][:-1] # [:-1] in order to remove '\n'
                            pdbname_g = self.get_pdbid(g)[0]
                            protein_name_g = self.get_pdbid(g)[1]
                            chains_g = self.get_pdbid(g)[2]
                            if protein_name_f == protein_name_g:
                                protein_type = 'same'
                            else:
                                protein_type = 'different'
                            for chain_g in chains_g:
                                spec_g = self.get_labels_spec_for_chain(protein_name_g, chain_g, self.domains[z])
                                cmd_cc = self.prep_run_cmd_for_two_chains(newpath, f, g, spec_f, spec_g, chain_f, chain_g, pdbname_f, pdbname_g, protein_type)
                                
                if self.m_options.m_worflow == 'both':
                    self.analysis(newpath, self.m_options.m_cluster_file, self.m_options.m_linkage)
            #step1_analysis_dendogram_builder_options = Cradle_utils_dendogram_options(newpath, self.m_options.m_cluster_file)
            #step1_analysis_dendogram_builder = Dendogram_loader(step1_analysis_dendogram_builder_options)
            #step1_analysis_dendogram_builder.run()
            elif self.m_options.m_worflow == "analysis":
                #os.chdir(newpath)
                self.analysis(newpath, self.m_options.m_cluster_file, self.m_options.m_linkage)                
            
            os.chdir(initial_path)
            z = z + 1


    def run(self):
        print('Identifying specfile...')
        self.get_spect_files()
        print('Specfile identification complete.')
        print('Read database information...')
        self.info_pdb = self.get_pdb_info()
        self.process()
