#!/usr/bin/python

#####################################MODULES####################################
import re  #regular expressions
import sys #misc system
import os
import pandas as pd
import numpy as np
import shutil #python 3
#import distutils.spawn #python 2
from os.path import expanduser # Accessing environment variable
from multiprocessing import Pool
#from Bio.PDB import *

# Parameters for step 3
#i################################################################################

class Cradle_step3_options(object):

    def __init__(self, pdbdir, specdir, csv_file_info, cluster_file, label_coord, verbose):
        self.m_pdbdir = pdbdir
        self.m_specdir = specdir
        self.m_csv_file_info = csv_file_info
        self.m_state_color_map_file = cluster_file
        self.m_label_coord = label_coord
        self.m_verbose = verbose


# Step 3
#i################################################################################
##\sbl_add_package_main_class{Molecular_cradle, SBL::Molecular_cradle_step3::Cradle_step3,
##                            Compute interfaces for given pdb files for every specified subdomains.
##                       }
class Cradle_step3:

    def __init__(self, cradle_step1_options):
        self.m_options = cradle_step1_options

        # map for spec files
        self.spec_per_protein = {}

        # list domains
        self.domains = []

        # regular expression domains (folder-name)(/)(protein-name)(_)(rmsd-type)(_)((sub)domain)(_)(chain-id)(.spec)
        self.re_domains = re.compile('(/)(\w+)(_)(l?)(rmsd)(c?)(_)(\w+)(_)(\w+)(.spec)')

        # we want to retreive just the pdb id from the path
        self.re_pdb_info = re.compile("(/)(\w\w\w\w)(.pdb)")
        
        self.re_inter_subdomains = re.compile("(\w)(_)(\w+)(\w)(_)(\w+)(: )(\w+)( atoms)")


    # retrieve specfile name per protein, store it in a dictionary (self.spec_per_protein) and get studied (sub)domain name in specfile name
    # Input : None, find needed files from ls command (which is all the spec file in self.m_options.m_idir)
    # Output : self.spec_per_protein = {'Protein name': {'chain': [specfile]}}
    def get_spect_files(self): 
        ls_cmd = 'find %s -type f -name "*.spec"' % self.m_options.m_specdir
        spec_files = os.popen(ls_cmd).readlines()
        for spec_file in spec_files:
            rem = self.re_domains.search(spec_file)
            if rem:
                domain = rem.group(4) + rem.group(5) + rem.group(6) + rem.group(7) + rem.group(8) # group together rmsd-type and (sub)domain name
                protein_name = rem.group(2).upper()
                # add information in list and dictionary if missing
                if domain not in self.domains:
                    self.domains.append(domain)
                if protein_name not in self.spec_per_protein:
                    chains_in_spec = {rem.group(10): [spec_file[:-1]]}
                    self.spec_per_protein[protein_name]= chains_in_spec
                elif rem.group(10) not in self.spec_per_protein[protein_name]:
                    self.spec_per_protein[protein_name][rem.group(10)] = [spec_file[:-1]]
                else:
                    self.spec_per_protein[protein_name][rem.group(10)].append(spec_file[:-1])
            else:
                sys.exit('Specification file name not correct (%s)' % spec_file)
        return spec_files
           

    # Build a dataframe from the info file
    # Input : self.m_options.m_csv_file_info
    # Output : self.m_options.m_csv_file_info as pandas dataframe
    def get_pdb_info(self):
        df = pd.read_csv(self.m_options.m_csv_file_info, sep =';') # /!\ doesn't work if wrong seperator or if there are ' '
        return df                

    # Find all pdb files in the input folder and list it
    # Input : self.m_options.m_idir input data folder
    # Output : list containing all the pdb files in the data input folder
    def load_pdb_files(self, directory):
        if not os.path.exists(directory):
            sys.exit ( "Directory does not exist" )
        ls_cmd = 'find %s -type f -name "*.pdb"' % directory
        files = os.popen(ls_cmd).readlines()
        return files

    # Load colormap of states from options to df
    # Input : self.m_options.m_state_color_map_file
    # Output : datafram containing the color coded per state per pdb such as  => pdbid_chains;state;color
    def read_check_color_map(self):
        df = pd.read_csv(self.m_options.m_state_color_map_file, sep= ';', header = 0, index_col=False)
        if 'black' in list(df['color']): # check whether default color "black" was used by user
            print('Color setting error : You set "black" as a color for one of your cluster in the color map file (%s). As it is the default color for "no assigned cluster", choose an other color and start over again.')
            sys.exit()
        else:
            return df

    # Sort monomers ids per state
    # Input : labels, state color map 
    # Output : state_of_monomers_id = {'state':[monomer id within list of monomers]}
    def get_state_of_all_monomers(self): #different version
        self.state_map = self.read_check_color_map()
        state_of_monomers = {}
        monomers = []
        i = 0
        while i < len(self.state_map['state']):
            monomers.append(self.state_map['PDB'][i])
            if self.state_map['state'][i] not in state_of_monomers:
                state_of_monomers[self.state_map['state'][i]] = [self.state_map['PDB'][i]]
            else:
                state_of_monomers[self.state_map['state'][i]].append(self.state_map['PDB'][i])
            i+=1
        return state_of_monomers, monomers

    def get_info_prot_states(self):
        monomers_per_states, monomers = self.get_state_of_all_monomers()
        monomers.sort()
        states = list(monomers_per_states.keys())        
        return states, monomers, monomers_per_states


    # Get information in the dataframe built in get_pdb_info()
    # Input : pdb file name
    # Output : pdbname, protein name, chains id for that specifique file
    def get_pdbid(self, pdb, info_pdb):
        re_name = self.re_pdb_info.search(pdb)
        pdbname = re_name.group(2)
        if pdbname in list(info_pdb['pdb']):
            index = info_pdb.loc[info_pdb['pdb'] == pdbname].index.item() 
            protein_name = info_pdb.loc[info_pdb['pdb'] == pdbname, 'protein'].iloc[0].upper()
            chains = info_pdb.loc[info_pdb['pdb'] == pdbname, 'chains'].iloc[0]
            return pdbname, protein_name, chains
        else:
            print('Input Error: PDB %s was not specified in input file "%s". Please, add the missing pdb, and start over again.' % (pdbname, self.m_options.m_csv_file_info))
            sys.exit()

    # get information needed for a run from filename and get_pdbid(). Returns a tuple with (path in which the data will be stored, first filename, first pdbname, first chain_id, first specfile, second filename, second pdbname, second chain_id, second specfile and protein type)
    # Input : filename of the compared pdbfiles and compared domain
    # Output : all needed information for the exe per file (filename, pdbname, chain id, specfile)
    def prep_run_info(self, filename_f, monomers_per_states):
        input_info_protein_f = self.get_pdbid(filename_f, self.info_pdb) #TODO add un check pour verifier qu'il n'y a les interfaces que d'une proteine #output (pdbid, protein name, chains)
        for chain_id_f in input_info_protein_f[2]:
            pdb_id_with_chain = input_info_protein_f[0] + '_' + chain_id_f
            for key, values in monomers_per_states.items():
                if pdb_id_with_chain in values:
                    state = key
                    break #to avoid going through all the values if already found
                
            specfile_f = self.spec_per_protein[input_info_protein_f[1]][chain_id_f] 
            folder_name = './intra_interfaces_%s' % state 
            output_name = input_info_protein_f[1] + '_' + input_info_protein_f[0] + '_' + chain_id_f + '_' + state #outputname = nom du dossier + nom de la protein + nom du pdb + chain + etat
            self.all_needed_info.append((filename_f, specfile_f[0], chain_id_f, state, input_info_protein_f[0], folder_name, output_name)) #TODO check there is only one spec per chain in folder

    # prepare the command line to compare the chain of f and g in chain configs ccA_f and ccA_g
    # Input : all informations related to the compared files (file, pdbname, chain id, specfile)
    # Output :  command to launch   
    def prep_run_cmd_for_two_chains(self, infos):
        f, spec_f, chain_f, confo_f, pdbname_f, directory_f, output_name_f = infos
        cmd_f = "-f %s --domain-labels %s --directory %s --verbose --output-prefix %s --log --load-chains %s -p3" % (f, spec_f, directory_f,output_name_f, chain_f)
        # executable
        exe_sbl = shutil.which("sbl-bif-domainsW-atomic.exe") #python3
        if not exe_sbl:
            sys.exit("Exe not found")
        cmd = "%s %s" % (exe_sbl, cmd_f)
        os.system(cmd)
        if self.m_options.m_verbose >= 1:
            print(cmd)


    def bif_calculator(self):
        states, monomers, monomers_per_states = self.get_info_prot_states()
        #TODO recuperer le nom de la protein et le mettre dans le nom de dossier
        for state in states:
            newpath = 'intra_interfaces_%s' % state
            if not os.path.exists(newpath):
                os.makedirs(newpath)     
            else:
                sys.exit()

        # prepare all needed information before launch interface calcul
        self.all_needed_info = []
        i = 0
        # loop over all the pdb files
        for i in range(0, len(self.files)):
            f = self.files[i][:-1] # [:-1] in order to remove '\n'
            self.prep_run_info(f, monomers_per_states)

        pool = Pool()
        cmd_cc = pool.map(self.prep_run_cmd_for_two_chains, self.all_needed_info) # launch exe in parallel                


############################################################


    # return list with all the log files in the given folder
    # Input : log file output of bif_calculator
    # Output : list of all log files produced by bif_calculator
    def load_result_files(self, folder):
        if not os.path.exists(folder):
            sys.exit ( "Directory does not exist" )
        ls_cmd = 'find %s -type f -name "*log.txt"' % folder
        files = os.popen(ls_cmd).readlines()
        return files

    # Compute the occurence of an interface, and list the size of every interfaces between all pairs of subdomain
    # Input : list of all log files produced by bif_calculator
    # Output : for each state matrice of interfaces median size and std, and table with occurence and size of every interface
    def bif_analysis(self, folder):
        files = self.load_result_files(folder)
        df = pd.DataFrame(columns=['Interactions', 'Occurrence'])
        
        df['Occurrence']= df['Occurrence'].astype(int)

        all_number_of_atoms = {}

        files = self.load_result_files(folder)
        for filename in files:
            filin = open(filename[:-1], 'r')
            f = filin.readlines()
            for line in f:
                if line[:2] == '--' and line[-2:-1] == '.':
                    rem = self.re_inter_subdomains.search(line)
                    if rem:
                        interaction = '%s %s' % (rem.group(3), rem.group(6))
                        k = 0
                        j = 0
                        while k < len(df['Interactions']):
                            if df['Interactions'][k] == interaction:
                                j = 1
                                break
                            else:
                                k = k + 1
                        if j == 0:              
                            df.loc[k, 'Interactions'] = interaction
                            df.loc[k, 'Occurrence'] = 1
                            all_number_of_atoms[df.loc[k, 'Interactions']] = [int(rem.group(8))]
                        elif j == 1:
                            df.loc[k, 'Occurrence'] += 1
                            all_number_of_atoms[df.loc[k, 'Interactions']].append(int(rem.group(8)))

        df['Nb of atoms'] = df['Interactions'].map(all_number_of_atoms)

        counter = 0
        i = 0
        test = (len(files)*100)/100
        median_values = []
        std_values = []
        occurrences = []
        state = folder[-2:-1]

        filout = open('interaction_and_median_nb_of_atoms_state_%s.csv' % state, 'w')
        filout2 = open('interaction_and_std_nb_of_atoms_state_%s.csv' % state, 'w')
        filout.write('Interactions;Nb of atoms\n')
        filout2.write('Interactions;Standard Deviation\n')
        while i < len(df['Occurrence']):
            if int(df['Occurrence'][i]) >= test:
                occurrences.append(df['Occurrence'][i])
                counter = counter + 1
                median_value = int(np.median(df['Nb of atoms'][i])) #TODO returns float while shouldn't
                std_value = np.std(df['Nb of atoms'][i])
                filout.write('%s;%s\n'% (df['Interactions'][i], median_value))
                filout2.write('%s;%s\n'% (df['Interactions'][i], "{:.2f}".format(std_value)))
                median_values.append(median_value)
                std_values.append(std_value)
            i = i + 1

        filout.close()
        filout2.close()
        df.to_csv('bif_result_state_%s.csv' % state, sep=';')    



############################################################


    # Write a table matrix summing up the median size of every interface for each state
    # Input : interaction_and_median_nb_of_atoms_state of each state
    # Output : median_result_matrix.csv (matrix summing up the median size of every interface for each state)    
    def bif_result_writer(self):
        monomers_per_states, monomers = self.get_state_of_all_monomers()
        monomers.sort()
        states = list(monomers_per_states.keys())   
        interfaces_per_states = {}
        
        # Build dict where for each state you will have a dict which map for each pair of subdomain the median value of the interface
        for k in states:
            interfaces_per_states[k] = {}
            
            
        # Step 1: Get all the values and interactions for each state
        for state in states:
            filin1 = open('interaction_and_median_nb_of_atoms_state_%s.csv' % state, 'r')
            lines1 = filin1.readlines()
            for line1 in lines1[1:]:
                #split line using a regular expression which is a seq. of at least one space
                aux = re.split(";", line1.rstrip())
                subdomains = re.split(" ", aux[0].rstrip())
                interfaces_per_states[state][subdomains[0], subdomains[1]] = float(aux[1])
                interfaces_per_states[state][subdomains[1], subdomains[0]] = float(aux[1])

        #Step 2: get all interactions
        i = 0
        interactions = {}
        header = ['TM', 'aHelix', 'DC', 'DN', 'PC1', 'PC2', 'PN1', 'PN2', 'Loop1', 'Loop2', 'Loop3', 'Loop4', 'Loop5', 'Loop6', 'Loop7', 'Loop8', 'Loop9', 'Loop10', 'Loop11']
        list_for_fc = []
        while i < len(header):
            j = 0
            while j < len(header):
                if (header[i], header[j]) not in interactions and (header[j], header[i]) not in interactions:
                    interface_values = []
                    for state in states:
                        if (header[i], header[j]) in interfaces_per_states[state]:
                            interface_values.append(int(interfaces_per_states[state][(header[i], header[j])]))
                        else:
                            interface_values.append(0)
                    
                    if set(interface_values) == {0}:
                        interactions[(header[i], header[j])] = 'o'
                    else:
                        s_list = ' / '.join(map(str,interface_values))
                        interactions[(header[i], header[j])] = s_list
                j+=1
            i+=1


        df = pd.DataFrame(columns= header, index= header)        
        for key, value in interactions.items():
            df.loc[[key[0]],[key[1]]] = value
   
        #Step 4: write .csv output file
        df.to_csv('median_result_matrix.csv', sep = ';', na_rep = "")
        


    def run(self):
        # Initialize input files
        if self.m_options.m_verbose >= 1:
            print('Identifying specfile...')
        self.specfiles = self.get_spect_files()
        if self.m_options.m_verbose >= 1:
            print('Specfile identification complete.')
        if self.m_options.m_verbose >= 1:
            print('Identifying pdbfile...')
        self.files = self.load_pdb_files(self.m_options.m_pdbdir)
        self.files.sort()
        if self.m_options.m_verbose >= 1:
            print('PDB identification complete.')
            print('Read database information...')
        self.info_pdb = self.get_pdb_info()        

        # Calcul bif
        self.bif_calculator()
      
        # Analyze bif output
        # give you the immediate child directories
        all_directories = next(os.walk('.'))[1]
       
        # select the working directories for the bif analysis
        for folder in all_directories:
            if 'intra_interfaces' in folder:
                working_dir = './%s/' % folder
                self.bif_analysis(working_dir) #run analysis
                
        # write csv matrix
        self.bif_result_writer()
