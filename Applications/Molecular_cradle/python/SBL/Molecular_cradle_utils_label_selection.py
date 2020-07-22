#! /usr/bin/python

import re  #regular expressions
import sys #misc system
import os
import math
import pandas as pd
import numpy as np
#from optparse import OptionParser
from os.path import expanduser
from Bio.PDB import *
import matplotlib.pyplot as plt
import matplotlib.lines as mlines
import matplotlib.transforms as mtransforms
from matplotlib.ticker import AutoMinorLocator


## Ignoring warnings from Biopython
#i################################################################################
import warnings
from Bio import BiopythonWarning
warnings.simplefilter('ignore', BiopythonWarning)


# # Parameters for Label_Selector
#i################################################################################
class Cradle_utils_label_selection_options(object):

    def __init__(self, idir, pdbfiles, pdb_info, cluster_file, label_coord):
        self.m_idir = idir
        self.m_pdbfiles = pdbfiles
        self.m_pdb_info = pdb_info
        self.m_state_map_file = cluster_file
        self.m_label_coord = label_coord


#TODO add as argument folder in which you write the csv file and check if it exist, if not, creat folder

# Write_Matrix_per_label
#i################################################################################

class Write_Matrix_per_label:

    def __init__(self, cradle_utils_label_selection_options, state_map, newpath):
        self.m_options = cradle_utils_label_selection_options
        self.state_map = state_map
        self.newpath = newpath
        self.homedir = os.path.expanduser('~')

        # maps a pdb of interest to the chain to be processed e.g. {('4zit_C_E', '4zit_E_B'): '0.454'}
        self.lrmsd_per_label = {}

        # labels specifying domains or sub-domains
        self.sdomain_labels  = []

        # we want to graph "2dhh_A_B" and "2dr6_A_E" (pdbid_chainid_stateid) in a long filename string such as
        # # /user/fcazals/home/projects/proj-research/melsim-papers/python/lrmsd_domain_test/2dhh_A_vs_2dr6_A__labels_lrmsd.txt
        # the regex is meant to catch pdbfilename_chainid
        self.re_pdb_label = re.compile("(\w\w\w\w_\w)_vs_(\w\w\w\w_\w)")

        # we want to graph 'A_vs_E' in a long string file such as
        # # /user/fcazals/home/projects/proj-research/melsim-papers/python/lrmsd_domain_test/2dhh_A_vs_2dr6_A__labels_lrmsd.txt
        # the regex is meant to catch state id 
        self.re_pdb_lrmsd_state = re.compile('(\w)(_vs_)\w\w\w\w_\w_(\w)')
        
        #
        self.re_get_monomer_state = re.compile('(\w\w\w\w)(_)(\w)(_)(\w+)')

    # load all the lrmsd files in selected folder
    def load_lrmsd_files(self):
        if not os.path.exists(self.m_options.m_idir):
            print(self.m_options.m_idir)
            sys.exit ( "Directory does not exist" )
        ls_cmd = 'find %s -type f -name "*.txt"' % self.m_options.m_idir
        files = os.popen(ls_cmd).readlines()
        files.sort()
        return files

    # store all computed labels in a list
    def load_domains_subdomains_labels(self, files): 
        self.sdomain_labels = []
        filin = open(self.files[0][:-1], 'r')
        lines = filin.readlines()
        for line in lines[1:-1]: #'[1:' to avoid intro sentence, ':-1' to avoid weighted value
            aux = re.split("\s+", line.rstrip())
            if aux[0] not in self.sdomain_labels:
                self.sdomain_labels.append(aux[0])

    # in order to have pdb1_A_vs_pdb_2_B and pdb_2_B_vs_pdb1_A in map
    def get_sorted_key_for_monomers(self, a, b):
        if a<b: return (a,b)
        else:
            return (b,a)
        
    def build_state_map(self):
        df = pd.read_csv(self.m_options.m_state_map_file, sep= ';', header = 0, index_col=False)
        return df        

    # load chain comparison mapping (ex: <label1> { ['pdb_1_A' , 'pdb_2_E'] = <lRMSD>})
    def load_chain_mapping(self, files, label):
        str_label = label
        for filename in self.files:
            filin = open(filename[:-1], 'r')
            lines = filin.readlines()
            for line in lines[1:]:
                aux = re.split("\s+", line.rstrip())
                if aux[0] == str_label:
                    # ~/projects/proj-research/melsim-papers/python/lrmsd_domain_test/2dhh_A_vs_2dr6_A__labels_lrmsd.txt
                    # grab 2dhh_A_vs_2dr6_A
                    rem = self.re_pdb_label.search(filename)
                    if rem:
                        name_1 = rem.group(1) + '_' + self.state_map.loc[self.state_map['PDB'] == rem.group(1), 'state'].iloc[0]
                        name_2 = rem.group(2) + '_' + self.state_map.loc[self.state_map['PDB'] == rem.group(2), 'state'].iloc[0]
                        sorted_key = self.get_sorted_key_for_monomers(name_1 , name_2 )
                        self.lrmsd_per_label[ sorted_key ] = aux[1]
                    break # to not continue the loop once the right label is found
                else:
                    continue

    # filling the empty dataframe with the map in load_chain_mapping
    def fill_table(self, monomers_f, monomers_g, df):
        for i in range(0,len(monomers_f)):
            for j in range(i+1,len(monomers_g)):
                monomer_i = monomers_f[i]
                monomer_j = monomers_g[j]
                # (name_i, name_j) or (name_j, name_i) is in lrmsd_per_label
                df.loc[ monomer_i, monomer_j] = self.lrmsd_per_label[monomer_i,  monomer_j]
                

    def build_table_for_label(self, label, path):
        # sorted list of 2dhh_A
        monomers = []
        monomers_per_states = {}

        # lrmsd_per_label : (2dhh_A, 2dr6_A) -> 2.5
        self.load_chain_mapping(self.files, label)


        for value in self.lrmsd_per_label:
            if value[0] not in monomers:
                monomers.append(value[0])
            elif value[1] not in monomers:
                monomers.append(value[1])
            else:
                continue
        # lexicographic sort
        monomers.sort()
        
        for monomer in monomers:
            rem_state = self.re_get_monomer_state.search(monomer)
            if rem_state:
                if rem_state.group(5) not in monomers_per_states:
                    monomers_per_states[rem_state.group(5)] = [monomer]
                else:
                    monomers_per_states[rem_state.group(5)].append(monomer)

        states = list(monomers_per_states.keys())
        
        for k in range(0, len(states)):
            for l in range(k, len(states)):
                df_states = pd.DataFrame(index=monomers_per_states[states[k]], columns=monomers_per_states[states[l]])
                self.fill_table(monomers_per_states[states[k]], monomers_per_states[states[l]], df_states)
                outputname = self.newpath + label + '_' + states[k] + 'vs' + states[l] + '.csv'
                df_states.to_csv(outputname, sep='\t')

        # creation of a dataframe of len(N * n) with N pdb files and n chains
        df = pd.DataFrame(index=monomers, columns=monomers)
        self.fill_table(monomers, monomers, df)

        # write dataframe in csv file
        outputname = self.newpath + label + '.csv' #TODO add protein name
        df.to_csv(outputname, sep='\t')


    def run(self):
        self.files = self.load_lrmsd_files()
        self.load_domains_subdomains_labels(self.files)

        # loop in order to get a matrix per lrmsd label
        for label in self.sdomain_labels:
            print(label)
            self.build_table_for_label(label, self.newpath)
            




# Statistic per label
#i################################################################################
class Stat_per_label:

    def __init__(self, directory, path):
        self.path_to_write2 = path

        self.homedir = os.path.expanduser('~')

        # directory of lrmsd per pair per label
        self.lrmsd_dir = '%s' % (directory)
        
        #
        self.re_per_label_files = re.compile('(\w)(vs)(\w)(.csv)')
        
        #
        self.re_get_label_name = re.compile('(\w*)(.csv)')
        
        #
        self.all_tested_labels = []
        

    def get_all_compared_labels(self):
        if not os.path.exists(self.lrmsd_dir):
            print(self.lrmsd_dir)
            sys.exit ( "Directory does not exist" )
        ls_cmd = 'find %s -type f -name "*.csv"' % self.lrmsd_dir
        self.files = os.popen(ls_cmd).readlines()
        self.files.sort()
        for filename in self.files:
            print(filename)
            rem_label = self.re_per_label_files.search(filename[:-1])
            if rem_label:
                self.all_tested_labels.append(filename[:-1])
        return self.all_tested_labels


    def process(self):
        #get files from function
        files = self.get_all_compared_labels()
        labels = []
        means = []
        medians = []
        mins = []
        maxs = []
        stds= []
        for filename in files:
            #get labelname
            rem_labelname = self.re_get_label_name.search(filename)
            if rem_labelname:
                labelname = rem_labelname.group(1)
            labels.append(labelname)
            #read dataframe
            df = pd.read_csv(filename, delimiter='\t', index_col=0)#, dtype=np.float64)
            df = df.fillna(66.6)
            #get values from dataframe
            values_in_list = df.values.tolist()
            clean_values = [] # list without 66.6
            for row in values_in_list:
                for value in row:
                    if value != 66.6 and value >0:
                        clean_values.append(round(value, 4))
                        
            #all stat #TODO creat function just for this
            std_value = round(np.std(clean_values), 4)
            stds.append(std_value)
            mean_value = round(np.mean(clean_values), 4)
            means.append(mean_value)
            median_value = np.median(clean_values)
            medians.append(median_value)
            min_value = np.min(clean_values)
            mins.append(min_value)
            max_value = np.max(clean_values)
            maxs.append(max_value)
            #results per label
            filoutname = self.path_to_write2 + labelname + '.txt'
            filout = open(filoutname, 'w')
            filout.write('%s\nAverage: %s\nMedian: %s\nStandard Deviation: %s\nMinimum: %s\nMaximum: %s\n' %(labelname, mean_value, median_value, std_value, min_value, max_value))
            filout.close()
        
        #Ranking per stat for labels #TODO creat function just for this
        stat_name = ['Average', 'Median', 'Standard Deviation', 'Minimum', 'Maximum']
        stats = [labels, means, medians, stds, mins, maxs]
        i = 0
        for stat in stats[1:]:
            vals = np.array(stat)
            sort_index = np.argsort(vals)
            print(stat_name[i])
            for index in sort_index:
                print(stats[0][index])
            print('\n')
            i = i + 1

            
    def run(self):
        self.process()



# Get Mean Displacement per label
#i################################################################################

class Get_Mean_Displacement:

    def __init__(self, cradle_utils_label_selection_options, directory): #, label_coord):
        self.m_options = cradle_utils_label_selection_options
        self.path = os.path.join(os.getcwd(), directory)
        
        self.homedir = os.path.expanduser('~')
        
        self.re_label = re.compile("(\w+)(_\wvs\w)(.txt)")
        # we want to graph "2dhh" and "2dr6" in a long filename string such as
        # ~/projects/proj-research/melsim-papers/structures/acrb/asymmetric/wild-type/ABC/pdb/2dhh.pdb\n
        self.re_pdb_name = re.compile("\w\w\w\w.pdb")        
        
        # map for one pdb the str used for acrb chains: '5o66' -> ['J', 'K', 'L'], '2dr6' -> ['A', 'B', 'C']
        self.pdbid_to_chainids = {}        



    # reads a pdb and get a the list correspondig to the chains you have in it {'5o66' = ('J', 'K', 'L') , '2dr6' = ('A', 'B', 'C'), '2hrt' = ('A', 'B', 'C', 'D', 'E', 'F')}
    def load_map_pdbid_to_chainids(self, pdbname, pdb, pdbinfo):    #TODO equivalent existe deja dans utils_distance (get_pdbid())  avec ici une etape en plus
        if pdbname in list(pdbinfo['pdb']):
            index = pdbinfo.loc[pdbinfo['pdb'] == pdbname].index.item()
            chains = pdbinfo.loc[pdbinfo['pdb'] == pdbname, 'chains'].iloc[0]
            chains = tuple(list(chains))
            
        ## '2dr6' = ('A', 'B', 'C')
        self.pdbid_to_chainids[ pdbname ] = chains #TODO verifier/passer toutes les chaines en 
        parser = PDBParser()
        self.structure = parser.get_structure('PHA-L', pdb) #PHA-L is a user defined name for the structure, can't not write one


    def get_pdbid(self, pdb):
        re_name = self.re_pdb_name.search(pdb)
        filename = re_name.group()
        pdbname = re.sub('.pdb', '', filename)
        return pdbname


    def get_coord_per_label(self, labels):
        coords = {}
        filin = open(self.m_options.m_label_coord, 'r')
        f = filin.readlines()
        for line in f[1:]: # '[1:]' to avoid header
            aux = re.split(",", line.rstrip())
            if aux[0] in coords:
                print('Input error: Subdomain (%s) coordinates specified more than onces. Change subdomain name or write all intervals in one line.' % aux[0])
                sys.exit()
            else:
                coord_value = []
                i = 1
                while i < len(aux):
                    coord_value.append((int(aux[i]),int(aux[i+1])))
                    i+=2
                coords[aux[0]] = coord_value
        return coords


    # list all the studied subdomains
    def list_labels(self, directory):
        labels = []
        if not os.path.exists(directory):
            sys.exit ( "Directory does not exist" )
        ls_cmd = 'find %s -type f -name "*.txt"' % directory
        files = os.popen(ls_cmd).readlines()
        for filename in files:
            rem = self.re_label.search(filename)
            if rem:
                if rem.group(1) not in labels:
                    labels.append(rem.group(1))
        labels.sort()
        return labels
        
    #gives minimum and maximmnum value of CA's bfactor and then calculate the value of the mean square displacement from it
    def run(self): #TODO optimize (pour le moment, ouvre le fichier autant de fois qu'il y a de label. Plut[ot faire un dictionnaire avec les valeurs de bfacteur par label)
        labels = self.list_labels(self.path)
        bfactor_per_labels = {label:[] for label in labels}
        u_per_labels = dict.fromkeys(labels) # mean displacement
        
        coord_per_label = self.get_coord_per_label(labels)
        
        for pdbfile in self.m_options.m_pdbfiles:
            pdbname_f = self.get_pdbid(pdbfile[:-1])
            #print(pdbname_f)
            self.load_map_pdbid_to_chainids(pdbname_f, pdbfile[:-1], self.m_options.m_pdb_info)
            chain_ids = self.pdbid_to_chainids[pdbname_f]
            
            for model in self.structure.get_list(): #TODO size checker, in case one subdomain is very small (not resolved in structure)
                for chain in model.get_list():
                    for chain_id in chain_ids:
                        if chain_id == str(chain)[-2]:
                            for residue in chain.get_list():
                                if residue.has_id("CA"):
                                    ca = residue["CA"]
                                    res_id = residue.get_id()
                                    for label in coord_per_label:
                                        if any(lower <= res_id[1] <= upper for (lower, upper) in coord_per_label[label]):
                                            bfactor_per_labels[label].append(ca.get_bfactor())
        
        for label in bfactor_per_labels:
            av_bfactor = np.mean(bfactor_per_labels[label]) #TODO median? check article
            u = format(math.sqrt(av_bfactor/(8*(math.pi)**2)), '.4f')
            u_per_labels[label] = u
            
        test = pd.DataFrame(u_per_labels.items())
        test.to_csv('mean_displacement.csv', index = False, header = False, sep = ' ' )




# Draw plot mean displacement median lrmsd per label
#i################################################################################
class Subdomain_Selector_1:

    def __init__(self, directory):

        self.homedir = os.path.expanduser('~')
        self.statdir = directory
        
        #
        self.re_per_label_files = re.compile('(\w*)(_)(\w)(vs)(\w)(.txt)')
        
        self.re_mean_displacement = re.compile('(\w*)( mean displacement )(.*)')
        
        self.re_test = re.compile('(_)(\w*)(_)(\w*)')
        self.re_test2 = re.compile('(\w*)(_)')
        
        #
        self.all_tested_labels = []
        
    def get_stat_containing_files(self):
        if not os.path.exists(self.statdir):
            print(self.statdir)
            sys.exit ( "Directory does not exist" )
        ls_cmd = 'find %s -type f -name "*.txt"' % self.statdir
        self.files = os.popen(ls_cmd).readlines()
        self.files.sort()
        for filename in self.files:
            #print(filename)
            rem_label = self.re_per_label_files.search(filename[:-1])
            if rem_label:
                self.all_tested_labels.append(filename[:-1])
        return self.all_tested_labels
    
    def get_mean_deviation_values(self):
        filin = open('mean_displacement.csv', 'r')
        f = filin.readlines()
        self.labels = []
        self.u = []
        for line in f:
            aux = re.split(" ", line.rstrip())
            self.labels.append(aux[0])
            self.u.append(aux[1][:4]) # -1 to remove \n
                
    def data_into_df(self):
        files = self.get_stat_containing_files()
        self.get_mean_deviation_values()
        labels_stat = []
        medians = []
        for filename in files:
            filin = open(filename, 'r')
            f = filin.readlines()
            labels_stat.append(f[0][:-1])
            medians.append(float(f[2][8:-1]))
        headers = ['u'] + self.labels
        data = []
        line = []
        i = 0
        while i < len(self.labels):
            line.append(self.labels[i])
            line.append(self.u[i])
            j = 0
            while j < len(labels_stat):
                rem_test = self.re_test.search(labels_stat[j])
                if rem_test:
                    if str.lower(self.labels[i]) == str.lower(rem_test.group(2)):
                    #if str.lower(self.labels[i]) in str.lower(labels_stat[j]): #to check that the label of the file containing stats is the same as the label of the mean displacement (u)
                        line.append(medians[j])
                else:
                    rem_test2 = self.re_test2.search(labels_stat[j])
                    if rem_test2:
                        if str.lower(self.labels[i]) == str.lower(rem_test2.group(1)):
                            line.append(medians[j])
                    else:
                        print('ALERT!')
                j = j + 1
            i = i + 1
            #line.append(i)
            data.append(line)
            line = []
            
        
        headers = ['Subdomain', 'u', 'AvsA', 'AvsB', 'AvsE', 'BvsB', 'BvsE', 'EvsE'] #, 'x']
        df=pd.DataFrame(data, columns=headers)
        df.set_index('Subdomain', inplace=True)
        
        df = df.apply(pd.to_numeric)
        df.to_csv('subdomains_lrmsd_u.csv', sep='\t')
        
        newdf = pd.DataFrame(df) #copy df
        for ind in df.index: 
            counter = 0
            for column in df:
                if df[column][ind] > df['u'][ind]:
                    counter = counter + 1 
                    break
            if counter == 0:    # if there is not even one lrmsd above mean_displacement
                newdf=newdf.drop(ind) # remove the row
        
        newdf.to_csv('selected_subdomains_lrmsd_u.csv', sep='\t')
        
    def run(self):
        self.data_into_df()


# Project
#i################################################################################
class Label_selector:

    # This is the constructor of the class
    def __init__(self, cradle_utils_label_selection_options):
        self.m_options = cradle_utils_label_selection_options


    def build_state_map(self):
        df = pd.read_csv(self.m_options.m_state_map_file, sep= ';', header = 0, index_col=False)
        return df

    def run(self):
        path1 = './lrmsd_matrices/' 
        if not os.path.exists(path1):
            os.makedirs(path1)
        else:
            print('This folder already exist.')
            sys.exit()        
        
        self.state_map = self.build_state_map()
        writer_1_options = Cradle_utils_label_selection_options(self.m_options.m_idir, self.m_options.m_pdbfiles, self.m_options.m_pdb_info, self.m_options.m_state_map_file, self.m_options.m_label_coord)
        writer_1 = Write_Matrix_per_label(writer_1_options, self.state_map, path1)
        writer_1.run()



#########################        
        path2 = './lrmsd_stat/'       
        if not os.path.exists(path2):
            os.makedirs(path2)
        else:
            print('This folder already exist.')
            sys.exit()

        writer_2 = Stat_per_label(path1, path2)
        writer_2.run()

###########################        
        writer_3_options = Cradle_utils_label_selection_options(self.m_options.m_idir, self.m_options.m_pdbfiles, self.m_options.m_pdb_info, self.m_options.m_state_map_file, self.m_options.m_label_coord)
        writer_3 = Get_Mean_Displacement(writer_3_options, path2)        
        writer_3.run()

##########################
        selector_1 = Subdomain_Selector_1(path2)
        selector_1.run()


