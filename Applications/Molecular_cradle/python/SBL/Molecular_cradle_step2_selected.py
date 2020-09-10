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

from SBL import Molecular_cradle_utils_distance
from Molecular_cradle_utils_distance import *
from SBL import Molecular_cradle_utils_dendogram
from Molecular_cradle_utils_dendogram import *


# Parameters for step 2_selected
#i################################################################################
class Cradle_step2_selected_options(object):

    def __init__(self, files, domain, info_pdb, exe_type, linkage, verbose, cluster_file, label_coord, original_specfiles, step):
        self.m_files = files
        self.m_domain = domain
        self.m_info_pdb = info_pdb
        self.m_exe_type = exe_type
        self.m_linkage = linkage
        self.m_verbose = verbose
        self.m_cluster_file = cluster_file
        self.m_label_coord = label_coord
        self.m_original_specfiles = original_specfiles
        self.m_step = step


# Step 2_selected
#i################################################################################
##\sbl_add_package_main_class{Molecular_cradle, SBL::Molecular_cradle_step2_selected::Cradle_step2_selected,
##                            Compute distances (lRMSD or RMSDcomb) for given pdb files and perform a hierarchical clustering.
##                       }
class Cradle_step2_selected:

    def __init__(self, cradle_step2_2_options):
        self.m_options = cradle_step2_2_options

        # list domains
        self.domains = []

        # regular expression domains (folder-name)(/)(protein-name)(_)(rmsd-type)(_)((sub)domain)(_)(chain-id)(.spec)
        self.re_domains = re.compile('(\w+)(/)(\w+)(_)(\w+)(_)(\w+)(_)(\w+)(.spec)')

        # we want to retreive just the pdb id from the path
        self.re_pdb_info = re.compile("(/)(\w\w\w\w)(.pdb)")
        
        self.re_specfile_name = re.compile('(/)(\w*)(_)(l?rmsdc?)(_)(\w*)(_)(\w)(.spec)')


    # compute all possible combinations of labels for selected subdomains for step 2-3
    # Input : selected labels to combine (labels)
    # Output : all possible combinations of label in a list (result) except for null and single ones
    def setup_new_spectfiles(self, labels):
        result = []
        for i in range(0, len(labels)+1):
            for subset in itertools.combinations(labels, i):
                if len(subset) > 1: # to remove null combination and single ones (because already done in Molecular_cradle_step2_2)
                    result.append(subset)
        return result

    # prepare the combination of labels selected after step 2-2
    # Input: table_lrmsd_<linkage>_summary.csv, written during step 2-2 containing labels with correct clustering
    # Output: list of selected_labels from 2-2, all possible combinations of those labels in list from self.setup_new_spectfiles()
    def combination_select_labels(self):
        table_name = 'table_lrmsd_%s_summary.csv' %self.m_options.m_linkage
        find_table_cmd = 'find . -type f -name "%s"' % table_name 
        table_file = os.popen(find_table_cmd).readlines()
        
        # read Dataframe with clusterin correctness for single domains in order to select only the fully or partially correct ones
        df_labels = pd.read_csv(table_file[0][:-1], sep=';')
        
        selected_distance = []
        i = 0
        while i < len(df_labels['correctness']):
            if len(df_labels['correctness'][i]) > 1: # if C(X)
                selected_distance.append(df_labels['domain'][i])
            elif len(df_labels['correctness'][i]) == 1: #if 'C' or 'E'
                if df_labels['correctness'][i] == 'C':
                    selected_distance.append(df_labels['domain'][i])
            # useless to check if len = 0. Cannot happen as coded                
            i+=1

        selected_labels = []
        for distance in selected_distance:
            selected_labels.append(distance[6:]) #removes the "lrmsd_"
        
        combinations = self.setup_new_spectfiles(selected_labels)
        return selected_labels, combinations
    
    # list selected labels in after step 2-1
    # Input : selected_subdomains_lrmsd_u.csv, written during step 2-1
    # Output : selected_labels : list of labels which were identified as dynamic in step 2-1
    def list_selected_labels(self):
        # get selected labels
        df_selected_labels = pd.read_csv('selected_subdomains_lrmsd_u.csv', sep='\t')
        selected_labels_in_df = df_selected_labels.iloc[:,:1].values.tolist()  #returns nested list with all labels
        selected_labels = list(itertools.chain(*selected_labels_in_df)) # returns flatten list with all labels
        return selected_labels

    # Write new specfile to use
    # Input : list of labels from mean_displacement.csv, original specfile from self.m_options.m_original_specfiles (in order to have a model for every chain id)
    # Output : list of prepared specfilename (prepared spec), and prepared spec
    def prepare_new_spec(self): 
        newpath = 'spec_out/'
        prepared_spec = []
        # get all labels
        df_labels = pd.read_csv('mean_displacement.csv', sep=' ')
        labels_in_df = df_labels.iloc[:,:1].values.tolist()  #returns nested list with all labels
        labels = list(itertools.chain(*labels_in_df)) # returns flatten list with all labels
        
        # if we are in the third step of Molecular_cradle_step2 
        if self.m_options.m_step == 3:
            # selected labels
            selected_labels, combinations = self.combination_select_labels()
            
        # if we are in the second step of Molecular_cradle_step2
        elif self.m_options.m_step == 2:
            if not os.path.exists(newpath):
                os.makedirs(newpath)
            selected_labels = self.list_selected_labels()
            
        for specfile in self.m_options.m_original_specfiles:
            # Prepare model for new_specfiles with original specfiles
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
                # if we are in the second step of Molecular_cradle_step2
                if self.m_options.m_step == 2:
                    rmsd_type = 'lrmsd'
                # if we are in the third step of Molecular_cradle_step2
                elif self.m_options.m_step == 3:
                    rmsd_type = 'rmsdc'
                #out_spec_name_beginning = specfile[:-len(rem.group(0))] + rem.group(2) + rem.group(3) + rmsd_type + rem.group(5)
                out_spec_name_beginning = newpath + rem.group(2) + rem.group(3) + rmsd_type + rem.group(5)
                

                out_spec_name_end = rem.group(7) + rem.group(8) + rem.group(9)
                
            if self.m_options.m_step == 2:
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
                
            elif self.m_options.m_step == 3:
                #write spec file for each combination
                for combination in combinations:
                    combination_for_out = ''.join(combination)
                    #aux = re.split("\s+", selected_line.rstrip(' '))
                    out_spec_name = out_spec_name_beginning + combination_for_out + out_spec_name_end
                    filout = open(out_spec_name, 'w')
                    for line in lines:
                        if line == 'HERE':
                            # find the lines to write following the combination
                            for element in combination:
                                for i in range(len(selected_lines)):
                                    if element in selected_lines[i]:
                                        filout.write(selected_lines[i])
                        else:
                            filout.write(line)
                    filout.close()
                    prepared_spec.append(out_spec_name)

        return prepared_spec
    
    # get domain from spec file names
    # Input : list of all specfiles
    # Output : list (self.domains) of all domains covered by specfile 
    def get_domains_from_spec(self, spec_files): 
        for spec_file in spec_files:
            rem = self.re_domains.search(spec_file)
            if rem:
                domain = rem.group(5) + rem.group(6) + rem.group(7) # group together rmsd-type and (sub)domain name
                protein_name = rem.group(3).upper()
                # add information in list and dictionary if missing
                if domain not in self.domains:
                    self.domains.append(domain)

    # write clustering correctness in a csv file
    # Input : list off all correctness (correctness_all_data)
    # Output : csv file containing correctness for every label or combination of label
    def summarize_correctness_result_in_csv(self, correctness_all_data):
        if self.m_options.m_step == 2:
            output_name = 'table_lrmsd_%s_summary.csv' % self.m_options.m_linkage 
        elif self.m_options.m_step == 3:    
            output_name = 'table_rmsdc_%s_summary.csv' % self.m_options.m_linkage 
        header = ['domain', 'correctness']
        df_correctness = pd.DataFrame(correctness_all_data, columns=header)
        df_correctness.to_csv(output_name, sep=';' , index = False)


    def run(self):        
        initial_path = os.getcwd()
        files = self.m_options.m_files
        
        # Write new spec file for selected subdomains
        new_specfiles = self.prepare_new_spec()
        
        self.get_domains_from_spec(new_specfiles)

        correctness_all = []
        
        # For every subdomain
        for domain in self.domains:
            correctness_summary_of_one = [domain]
            # Compute distance
            #step_distance_options = Cradle_utils_distance_options(initial_path, domain, self.m_options.m_pdbdir, files, new_specfiles, self.m_options.m_specdir, self.m_options.m_info_pdb, self.m_options.m_exe_type, self.m_options.m_verbose)
            step_distance_options = Cradle_utils_distance_options(initial_path, domain, files, new_specfiles, self.m_options.m_info_pdb, self.m_options.m_exe_type, self.m_options.m_verbose)
            step_distance = Distance_calculator(step_distance_options)
            step_distance.run()
            
            # Draw dendogram and measure correctness
            step_analysis_dendogram_builder_options = Cradle_utils_dendogram_options(domain,self.m_options.m_cluster_file, self.m_options.m_linkage, self.m_options.m_verbose, 'yes')
            step_analysis_dendogram_builder = Dendogram_processor(step_analysis_dendogram_builder_options)
            correctness_domain = step_analysis_dendogram_builder.run()

            correctness_domain = ' '.join(correctness_domain) # to convert the list in a str
            correctness_summary_of_one.append(correctness_domain)
            correctness_all.append(correctness_summary_of_one)
            
               
        self.summarize_correctness_result_in_csv(correctness_all)
