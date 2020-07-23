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
import itertools

from SBL import Molecular_cradle_utils_distance_v2
from Molecular_cradle_utils_distance_v2 import *
from SBL import Molecular_cradle_utils_label_selection
from Molecular_cradle_utils_label_selection import *
from SBL import Molecular_cradle_utils_dendogram_v2
from Molecular_cradle_utils_dendogram_v2 import *


# Parameters for step 2_2
#i################################################################################

class Cradle_step2_2_options(object):

    def __init__(self, files, domain, pdbdir, specdir, info_pdb, exe_type, linkage, verbose, cluster_file, label_coord, original_specfiles):
        self.m_files = files
        self.m_domain = domain
        self.m_pdbdir = pdbdir
        self.m_specdir = specdir
        self.m_info_pdb = info_pdb
        self.m_exe_type = exe_type
        #self.m_cluster_file = cluster_file
        #self.m_worflow = workflow
        self.m_linkage = linkage
        self.m_verbose = verbose
        self.m_cluster_file = cluster_file
        self.m_label_coord = label_coord
        self.m_original_specfiles = original_specfiles


# Step 2_2
#i################################################################################
class Cradle_step2_2:

    def __init__(self, cradle_step2_2_options):
        self.m_options = cradle_step2_2_options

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
        
        self.re_specfile_name = re.compile('(/)(\w*)(_)(l?rmsdc?)(_)(\w*)(_)(\w)(.spec)')
        
        self.re_correctness = re.compile("(\[')(.*)('\])")


    # get information needed for a run from filename and get_pdbid(). Returns a tuple with (path in which the data will be stored, first filename, first pdbname, first chain_id, first specfile, second filename, second pdbname, second chain_id, second specfile and protein type)
    def prep_run_info(self, path, filename_f, filename_g, domain):
        input_info_protein_f = self.get_pdbid(filename_f)
        input_info_protein_g = self.get_pdbid(filename_g)
        if input_info_protein_f[1] == input_info_protein_g[1]:
            protein_type = 'same'
        else:
            protein_type = 'different'        
        for chain_id_f in input_info_protein_f[2]:
            #specfile_f = step1.get_labels_spec_for_chain(input_info_protein_f[1], chain_id_f, domain)
            for chain_id_g in input_info_protein_g[2]:
                specfile_g = step1.get_labels_spec_for_chain(input_info_protein_g[1], chain_id_g, domain)

                self.all_needed_info.append((path, filename_f, input_info_protein_f[0],chain_id_f, specfile_f, filename_g, input_info_protein_g[0], chain_id_g, specfile_g, protein_type))

    def prepare_new_spec(self):   
        prepared_spec = []
        # get all labels
        df_labels = pd.read_csv('mean_displacement.csv', sep=' ')
        labels_in_df = df_labels.iloc[:,:1].values.tolist()  #returns nested list with all labels
        labels = list(itertools.chain(*labels_in_df)) # returns flatten list with all labels
        
        # get selected labels
        df_selected_labels = pd.read_csv('selected_subdomains_lrmsd_u.csv', sep='\t')
        selected_labels_in_df = df_selected_labels.iloc[:,:1].values.tolist()  #returns nested list with all labels
        selected_labels = list(itertools.chain(*selected_labels_in_df)) # returns flatten list with all labels
        
        for specfile in self.m_options.m_original_specfiles:
            filin = open(specfile[:-1], 'r')
            f = filin.readlines()
            lines = []
            selected_lines = []
            for line in f:
                aux = re.split("\s+", line.rstrip(' '))
                if aux[0] in labels and aux[0] in selected_labels:
                    if len(selected_lines) == 0:
                        lines.append('HERE') # annotate the spot to replace by wished line
                    selected_lines.append(line)
                elif aux[0] in labels:
                    continue
                else:
                    lines.append(line)
            rem = self.re_specfile_name.search(specfile)
            if rem:
                out_spec_name_beginning = specfile[:-len(rem.group(0))] + rem.group(2) + rem.group(3) + 'lrmsd' + rem.group(5)
                #out_spec_name_beginning = rem.group(2) + rem.group(3) + 'lrmsd' + rem.group(5)
                out_spec_name_end = rem.group(7) + rem.group(8) + rem.group(9)
            for selected_line in selected_lines:
                aux = re.split("\s+", selected_line.rstrip(' '))
                out_spec_name = out_spec_name_beginning + aux[0] + out_spec_name_end
                filout = open(out_spec_name, 'w')
                for line in lines:
                    if line == 'HERE':
                        filout.write(selected_line)
                        continue
                    filout.write(line)
                filout.close()
                prepared_spec.append(out_spec_name)
        return prepared_spec

    def get_domains_from_spec(self, spec_files): 
        for spec_file in spec_files:
            rem = self.re_domains.search(spec_file)
            if rem:
                domain = rem.group(5) + rem.group(6) + rem.group(7) # group together rmsd-type and (sub)domain name
                protein_name = rem.group(3).upper()
                # add information in list and dictionary if missing
                if domain not in self.domains:
                    self.domains.append(domain)


    def summarize_correctness_result_in_csv(self, correctness_all_data):
        filout = open('table_rmsd_summary.csv', 'w')
        header = ';single;average;complete;ward\n'
        filout.write(header)
        print(correctness_all_data)
        sys.exit()
        for line in correctness_all_data:
            i = 0
            while i < len(line):
                if (i+1)%2==0:
                    j = 0
                    while j < len(line[i]):
                        rem_correctness = self.re_correctness.search(str(line[i][j]))
                        result = rem_correctness.group(2)
                        if j == (len(line[i])-1):
                            filout.write('%s\n' % result)
                        else:
                            filout.write('%s;' % result)
                        j+=1
                else:
                    filout.write('%s;' %line[i])
                i = i + 1

        filout.close()    


    def run(self):
#        initial_path = os.getcwd()
#        files = self.m_options.m_files
#        
#        ls_cmd = 'find %s -type f -name "*.spec"' % self.m_options.m_specdir
#        spec_files = os.popen(ls_cmd).readlines()
#        
#        ls_selected_cmd = 'find . -type f -name "subdomains_lrmsd_u.csv"'
#        selected_subdomain_file = os.popen(ls_selected_cmd).readlines()
#        #print(selected_subdomain_file)
#        #sys.exit()
#        
#        # Write new spec file for selected subdomains
#        new_specfiles = self.prepare_new_spec()


#        
        #new_specfiles= ['/user/msimsir/home/projects/proj-soft/sbl/Applications/Molecular_cradle/demos/data/step2/spec_files/acrb_rmsdc_subdomains_E.spec\n', '/user/msimsir/home/projects/proj-soft/sbl/Applications/Molecular_cradle/demos/data/step2/spec_files/acrb_rmsdc_subdomains_F.spec\n', '/user/msimsir/home/projects/proj-soft/sbl/Applications/Molecular_cradle/demos/data/step2/spec_files/acrb_rmsdc_subdomains_C.spec\n', '/user/msimsir/home/projects/proj-soft/sbl/Applications/Molecular_cradle/demos/data/step2/spec_files/acrb_rmsdc_subdomains_D.spec\n', '/user/msimsir/home/projects/proj-soft/sbl/Applications/Molecular_cradle/demos/data/step2/spec_files/acrb_rmsdc_subdomains_A.spec\n', '/user/msimsir/home/projects/proj-soft/sbl/Applications/Molecular_cradle/demos/data/step2/spec_files/acrb_rmsdc_subdomains_B.spec\n']
        
        #self.get_domains_from_spec(new_specfiles)

        
        self.domains = ['lrmsd_Loop11']

        print(self.domains)
        
        correctness_all = []
        
        # Compute distances for every subdomain
        for domain in self.domains:
            correctness_summary_of_one = [domain]
            print(domain)
#            step_distance_1_options = Cradle_utils_distance_options(initial_path, domain, self.m_options.m_pdbdir, files, new_specfiles, self.m_options.m_specdir, self.m_options.m_info_pdb, self.m_options.m_exe_type, self.m_options.m_verbose)
#            step_distance_1 = Distance_calculator(step_distance_1_options)
#            step_distance_1.run()
            #path = os.path.join(initial_path, domain)
            step1_analysis_dendogram_builder_options = Cradle_utils_dendogram_options(domain,self.m_options.m_cluster_file, self.m_options.m_linkage, self.m_options.m_verbose) #TODO rename
            step1_analysis_dendogram_builder = Dendogram_loader(step1_analysis_dendogram_builder_options) #TODO rename
            correctness_domain = step1_analysis_dendogram_builder.run()#TODO rename

            correctness_summary_of_one.append(correctness_domain)
            correctness_all.append(correctness_summary_of_one)
            
            
        self.summarize_correctness_result_in_csv(correctness_all)

        

        
