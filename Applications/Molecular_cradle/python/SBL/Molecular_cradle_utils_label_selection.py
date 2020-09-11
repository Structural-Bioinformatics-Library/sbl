#! /usr/bin/python

import re  #regular expressions
import sys #misc system
import os
import math
import pandas as pd
import numpy as np
from Bio.PDB import *

## Ignoring warnings from Biopython
#i################################################################################
import warnings
from Bio import BiopythonWarning
warnings.simplefilter('ignore', BiopythonWarning)


# # Parameters for Label_Selector
#i################################################################################
class Cradle_utils_label_selection_options(object):

    def __init__(self, idir, pdbfiles, pdb_info, cluster_file, spec_files):
        self.m_idir = idir
        self.m_pdbfiles = pdbfiles
        self.m_pdb_info = pdb_info
        self.m_state_map_file = cluster_file
        self.m_spec_files = spec_files

# Write_Matrix_per_label
#i################################################################################
# Class Write_Matrix_per_label
# * Input: a directory containing the result of all N(N-1)/2 pairwise comparisons
# * Output: matrix N x N of all distances between monomers per subdomain intra- and inter-state
#i################################################################################
class Write_Matrix_per_label:

    def __init__(self, cradle_utils_label_selection_options, state_map, newpath):
        self.m_options = cradle_utils_label_selection_options
        self.state_map = state_map
        self.newpath = newpath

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
        #self.re_pdb_lrmsd_state = re.compile('(\w)(_vs_)\w\w\w\w_\w_(\w)')

        # regex capturing pdbname_chain_state such as 2dr6_A_B => pdbname: 2dr6, chain: A, state: B
        self.re_get_monomer_state = re.compile('(\w\w\w\w)(_)(\w)(_)(\w+)')

    # load all the lrmsd files in selected folder
    # Input : self.m_options.m_idir folder containing input file (rmsdc)
    # Output : list of all input txt files (rmsdc)
    def load_lrmsd_files(self):
        if not os.path.exists(self.m_options.m_idir):
            print(self.m_options.m_idir)
            sys.exit ( "Directory does not exist" )
        ls_cmd = 'find %s -type f -name "*.txt"' % self.m_options.m_idir
        files = os.popen(ls_cmd).readlines()
        files.sort()
        return files

    # store all computed labels in a list
    # Input : first rmsdc file comtainting lrmsds
    # Output : subdomains for which a lrmsd has been computed
    def load_domains_subdomains_labels(self, files):
        self.sdomain_labels = []
        filin = open(self.files[0][:-1], 'r')
        lines = filin.readlines()
        for line in lines[1:-1]: #'[1:' to avoid intro sentence, ':-1' to avoid weighted value
            aux = re.split("\s+", line.rstrip())
            if aux[0] not in self.sdomain_labels:
                self.sdomain_labels.append(aux[0])

    # in order to have pdb1_A_vs_pdb_2_B and pdb_2_B_vs_pdb1_A in map
    # Input : 2 pdbname and chain
    # Output : return tuple of the other possible combination of comparison
    def get_sorted_key_for_monomers(self, a, b):
        if a<b: return (a,b)
        else:
            return (b,a)

    # map which monomer is in which state in a dataframe
    # Input : csv file self.m_options.m_state_map_file
    # Output : dataframe of self.m_options.m_state_map_file
    def build_state_map(self):
        df = pd.read_csv(self.m_options.m_state_map_file, sep= ';', header = 0, index_col=False)
        return df

    # load chain comparison mapping (ex: <label1> { ['pdb_1_A' , 'pdb_2_E'] = <lRMSD>})
    # Input : list of all input txt files (rmsdc) and label name
    # Output : self.lrmsd_per_label {<label> {['pdb_1_A' , 'pdb_2_E']= <lRMSD>}}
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
    # Input : pdbid_chainid for both compared monomer and the dataframe to fill
    # Output : filled dataframe
    def fill_table(self, monomers_f, monomers_g, df):
        for i in range(0,len(monomers_f)):
            for j in range(i+1,len(monomers_g)):
                monomer_i = monomers_f[i]
                monomer_j = monomers_g[j]
                # (name_i, name_j) or (name_j, name_i) is in lrmsd_per_label
                df.loc[ monomer_i, monomer_j] = self.lrmsd_per_label[monomer_i,  monomer_j]

    # build a matrix N x N of all distances between all monomers for a given label
    # Input : label and path to directory containing rmsdc files
    # Output : dataframe with a matrix N x N of all distances between all monomers for a given label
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
        outputname = self.newpath + label + '.csv'
        df.to_csv(outputname, sep='\t')

    def run(self):
        self.files = self.load_lrmsd_files()
        self.load_domains_subdomains_labels(self.files)

        # loop in order to get a matrix per lrmsd label
        for label in self.sdomain_labels:
            self.build_table_for_label(label, self.newpath)


#i################################################################################
# Class Stat_per_label
# * Input: a directory containing N x N matrix of all distances between monomers per subdomain intra- and inter-state
# * Output: txt files containing lrmsd statistics (lrmsd average, median, std, min and max) intra- and inter-state
#i################################################################################
class Stat_per_label:

    def __init__(self, directory, path):
        self.path_to_write2 = path

        # directory of lrmsd per pair per label
        self.lrmsd_dir = '%s' % (directory)

        # find file wih values comparing two states such as PC2_EvsA.csv were rmsd distance matrix is built for subdomain "PC2" between state E and A
        self.re_per_label_files = re.compile('(\w)(vs)(\w)(.csv)')

        # extract label name from a filename (basically allows us to remove path and extention from the filename)
        self.re_get_label_name = re.compile('(\w*)(.csv)')

        # list containing all tested label in the previous step
        self.all_tested_labels = []

    # get labels from output files of Write_Matrix_per_label.build_table_for_label() function
    # Input : self.lrmsd_dir (a directory containing N x N matrix of all distances between monomers per subdomain intra- and inter-state in csv files)
    # Output : a list (self.all_tested_labels) of all tested labels
    def get_all_compared_labels(self):
        # get all csv files in folder
        if not os.path.exists(self.lrmsd_dir):
            sys.exit ( "Directory does not exist" )
        ls_cmd = 'find %s -type f -name "*.csv"' % self.lrmsd_dir
        self.files = os.popen(ls_cmd).readlines()
        self.files.sort()
        #retrieve only files containing rmsd distance matrix between two states
        for filename in self.files:
            rem_label = self.re_per_label_files.search(filename[:-1])
            if rem_label:
                self.all_tested_labels.append(filename[:-1])
        return self.all_tested_labels

    # when given a list of values, return associated stats (std, mean, median, min, max)
    # Input : list of lrmsd values for a given label (values)
    # Output : return std, mean, median, min, max of those values
    def get_stat_values(self, values):
        std_value = round(np.std(values), 4)
        mean_value = round(np.mean(values), 4)
        median_value = np.median(values)
        min_value = np.min(values)
        max_value = np.max(values)
        return std_value, mean_value, median_value, min_value, max_value


    def run(self):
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
            else:
                sys.exit('An error occured. Non-conforme file was provide (%s)' % filename)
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

            # Compute and append to respective list stat values
            value_stats = self.get_stat_values(clean_values)
            stds.append(value_stats[0])
            means.append(value_stats[1])
            medians.append(value_stats[2])
            mins.append(value_stats[3])
            maxs.append(value_stats[4])

            #results per label
            filoutname = self.path_to_write2 + labelname + '.txt'
            filout = open(filoutname, 'w')
            filout.write('%s\nAverage: %s\nMedian: %s\nStandard Deviation: %s\nMinimum: %s\nMaximum: %s\n' %(labelname, value_stats[1], value_stats[2], value_stats[0], value_stats[3], value_stats[4]))
            filout.close()

#i################################################################################
# Class Get_Mean_Displacement
# * Input: pdbfiles and label coordinate file
# * Output: csv file (mean_displacement.csv) containing mean displacement per label
#i################################################################################
class Get_Mean_Displacement:

    def __init__(self, cradle_utils_label_selection_options, directory): 
        self.m_options = cradle_utils_label_selection_options
        self.path = os.path.join(os.getcwd(), directory)

        # get subdomains label from stat file written in step 2 such as Loop5_EvsA.txt => label: Loop5, comparison: state E against state A
        self.re_label = re.compile("(\w+)(_\wvs\w)(.txt)")

        # we want to graph "2dhh" and "2dr6" in a long filename string such as
        # ~/projects/proj-research/melsim-papers/structures/acrb/asymmetric/wild-type/ABC/pdb/2dhh.pdb\n
        self.re_pdb_name = re.compile("\w\w\w\w.pdb")

        # map for one pdb the str used for acrb chains: '5o66' -> ['J', 'K', 'L'], '2dr6' -> ['A', 'B', 'C']
        self.pdbid_to_chainids = {}


    # reads a pdb and get the list corresponding to the chains you have in it {'5o66' = ('J', 'K', 'L') , '2dr6' = ('A', 'B', 'C'), '2hrt' = ('A', 'B', 'C', 'D', 'E', 'F')}
    # Input : self.m_options.m_pdb_info, pdbname and
    # Output : dict self.pdbid_to_chainids[ pdbname ] = (chains)
    def load_map_pdbid_to_chainids(self, pdbname, pdb, pdbinfo):
        if pdbname in list(pdbinfo['pdb']):
            index = pdbinfo.loc[pdbinfo['pdb'] == pdbname].index.item()
            chains = pdbinfo.loc[pdbinfo['pdb'] == pdbname, 'chains'].iloc[0]
            chains = tuple(list(chains))

        ## '2dr6' = ('A', 'B', 'C')
        self.pdbid_to_chainids[ pdbname ] = chains

        # prepare structure for run()
        parser = PDBParser()
        self.structure = parser.get_structure('PHA-L', pdb) #PHA-L is a user defined name for the structure, can't not write one

    # extract pdbname from filename (containing filename and path)
    # Input : pdbfile name
    # Output : pdbname (id)
    def get_pdbid(self, pdb):
        re_name = self.re_pdb_name.search(pdb)
        filename = re_name.group()
        pdbname = re.sub('.pdb', '', filename)
        return pdbname

    # fetch coordinate of subdomain from subdomain label list and spec file and return dictionary such as coords{'TM': [(1, 28), (331, 494), (540, 558), (876, 1044)], 'Loop1': [(29, 42)], ...} Coordinates are contained in list of tuple
    # Input : labels and self.m_options.m_spec_files
    # Output : coordinates for every labels : coords{'<label1>': [(1,28), (40, 60)], '<label2>': [(29-39)],}
    def get_coord_per_label(self, labels):
        coords = {}
        filin = open(self.m_options.m_spec_files[0], 'r') # takes the first spec file only because this step is not supposed to use homologous/different proteins TODO
        f = filin.readlines()
        for line in f:
            res = list(filter(line.startswith, labels)) != [] 
            if res == True:
                aux = re.split(" ", line.rstrip())
                if aux[0] in coords: #if label coordinate are already in coords
                    print('Input error: Subdomain (%s) coordinates specified more than onces. Change subdomain name or write all intervals in one line.' % aux[0])
                    sys.exit()
                else:
                    # intialize list of tuple containing subdomain coordinates
                    coord_value = []
                    i = 1
                    while i < len(aux):
                        intervale = re.split("-", aux[i].rstrip())
                        if len(intervale) > 2:
                            sys.exit('Input error: Subdomain specification contain an interval with more than 2 integer. \n %s' % line)
                        # get first and last amino acid of subdomain insertion
                        coord_value.append((int(intervale[0]),int(intervale[1])))
                        i+=1
                    coords[aux[0]] = coord_value
        return coords


    # list all the studied subdomains
    # Input : directory containing lrmsd stat in .txt files per label
    # Output : list of labels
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

    #gives minimum and maximnum value of CA's bfactor and then calculate the value of the mean square displacement from it
    def run(self):
        labels = self.list_labels(self.path)
        bfactor_per_labels = {label:[] for label in labels}
        u_per_labels = dict.fromkeys(labels) # mean displacement

        coord_per_label = self.get_coord_per_label(labels)

        # retrieve bfactor values of residues per label
        for pdbfile in self.m_options.m_pdbfiles:
            pdbname_f = self.get_pdbid(pdbfile[:-1])
            self.load_map_pdbid_to_chainids(pdbname_f, pdbfile[:-1], self.m_options.m_pdb_info)
            chain_ids = self.pdbid_to_chainids[pdbname_f]

            for model in self.structure.get_list(): #TODO size checker, in case one subdomain is very small (or not resolved in structure)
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

        # Get mean displacement from bfactor for each label
        for label in bfactor_per_labels:
            av_bfactor = np.mean(bfactor_per_labels[label])
            u = format(math.sqrt(av_bfactor/(8*(math.pi)**2)), '.4f')
            u_per_labels[label] = u

        # Write obtained values in file
        mean_disp = pd.DataFrame(u_per_labels.items())
        mean_disp.to_csv('mean_displacement.csv', index = False, header = False, sep = ' ' )


#i################################################################################
# Class Subdomain_Selector_1
# * Input: lrmsd stat file per label and mean displacement per label containing file
# * Output: csv files (subdomains_lrmsd_u.csv and selected_subdomains_lrmsd_u.csv) containing mean displacement and lrmsd intra- and inter-state for (dynamic) subdomains
#i################################################################################
class Subdomain_Selector_1:

    def __init__(self, directory):
        self.statdir = directory

        # get subdomain and compared state lrmsd stats such as Loop9_BvsA.txt => subdomain: Loop9, state 1: B, state 2: A
        self.re_per_label_files = re.compile('(\w*)(_)(\w)(vs)(\w)(.txt)')

        # list containing all the test labels (subdomains)
        self.all_tested_labels = []

    # fetch stat containing file in self.statdir and store it in list self.all_tested_labels
    # Input : self.statdir = './lrmsd_stat/'
    # Output : self.all_tested_labels = ['<label1>_state1vsstate2>.txt', '<label1>_state2vsstate3>.txt', '<label2>_state1vsstate2>.txt', ]
    def get_stat_containing_files(self):
        if not os.path.exists(self.statdir):
            sys.exit ( "Directory does not exist (%s)" % self.statdir)
        ls_cmd = 'find %s -type f -name "*.txt"' % self.statdir
        self.files = os.popen(ls_cmd).readlines()
        self.files.sort()
        for filename in self.files:
            rem_label = self.re_per_label_files.search(filename[:-1])
            if rem_label:
                self.all_tested_labels.append(filename[:-1])
        return self.all_tested_labels

    # get mean displacement and subdomain label from mean_displacement.csv file and store them in list (self.u and self.labels)
    # Input : mean_displacement.csv
    # Output : self.labels = [<label1>, <label2>,] self.u = [<u-label1>, <u-label2>,]
    def get_mean_deviation_values(self):
        filin = open('mean_displacement.csv', 'r') # file written during previous step
        f = filin.readlines()
        self.labels = []
        self.u = []
        for line in f:
            aux = re.split(" ", line.rstrip())
            self.labels.append(aux[0])
            self.u.append(aux[1][:4]) # -1 to remove \n

    # Turn data into a Dataframe and write it in a file
    def run(self):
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
            regex_preparation = self.labels[i] + '_' # regex_preparation is here to avoid finding two similar labels (such as DC, DC1, DC2). If no regex_preparation is made, DC would be true in label_corresponding_index for DC1 and DC2 too.
            label_corresponding_index = [j for j in range(len(labels_stat)) if  re.search(regex_preparation, labels_stat[j])] # loop over labels_stat to find index of values containing regex_preparation and store it in a list.
            line = line + [medians[i] for i in label_corresponding_index] # add to line all the medians values for the index in label_corresponding_index
            i = i + 1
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


# Project
#i################################################################################
##\sbl_add_package_main_class{Molecular_cradle, SBL::Molecular_cradle_utils_label_selection::Label_selector,
##                            Selection of subdomains which are dynamic\, see paper,
##                            The selection of dynamic subdomains hinges on 4 steps
##                            1) Compute RMSDcomb for specifed subdomains
##                            2) write statistics of RMSDcomb per subdomain intra- and inter-states
##                            3) compute mean displacement per subdomain
##                            4) Write table comparing mean displacement to lrmsd per subdomain intra- and inter-states.
##                       }
class Label_selector:

    # This is the constructor of the class
    def __init__(self, cradle_utils_label_selection_options):
        self.m_options = cradle_utils_label_selection_options


    def build_state_map(self):
        df = pd.read_csv(self.m_options.m_state_map_file, sep= ';', header = 0, index_col=False)
        return df

    def run(self):
####### Step 1 : write rmsd distance matrix per subdomain per state in a folder
        path1 = './lrmsd_matrices/'
        if not os.path.exists(path1):
            os.makedirs(path1)
        else:
            sys.exit('This folder already exist.')

        self.state_map = self.build_state_map()
        writer_1_options = Cradle_utils_label_selection_options(self.m_options.m_idir, self.m_options.m_pdbfiles, self.m_options.m_pdb_info, self.m_options.m_state_map_file,  self.m_options.m_spec_files)
        writer_1 = Write_Matrix_per_label(writer_1_options, self.state_map, path1)
        writer_1.run()

####### Step 2 : write lrmsd statistics (lrmsd average, median, std, min and max) intra- and inter-state
        path2 = './lrmsd_stat/'
        if not os.path.exists(path2):
            os.makedirs(path2)
        else:
            sys.exit('This folder already exist.')

        writer_2 = Stat_per_label(path1, path2)
        writer_2.run()

####### Step 3 : compute mean displacement per subdomain from bfactor
        writer_3_options = Cradle_utils_label_selection_options(self.m_options.m_idir, self.m_options.m_pdbfiles, self.m_options.m_pdb_info, self.m_options.m_state_map_file, self.m_options.m_spec_files)
        writer_3 = Get_Mean_Displacement(writer_3_options, path2)
        writer_3.run()

####### Step 4 : write summary table comparing mean displacement to lrmsd per subdomain intra and inter-state
        selector_1 = Subdomain_Selector_1(path2)
        selector_1.run()
