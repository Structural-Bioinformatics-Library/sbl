import os, sys
import re
import numpy as np
import pandas as pd
import math as math
from collections import defaultdict
import shutil
import pdb

from Bio.PDB import Polypeptide, PDBParser, Selection


#######################################################################################
# Known problematic cases :
# If a same chain is implied in several interfaces that you wish to study (for the bsa in particular)
# Could be handled by adding a field to Chain_record which specifies who is the partner


########################################################################################
#Parse the input data

##\sbl_add_package_main_class{Multiple_interface_string_alignment, SBL::Multiple_interface_string_alignment::MISA_input_specification_parser ,
##                            Parse the input file, containing all the chains to compare. If no option --no_intervor is specified, run sbl-intervor-ABW-atomic.exe, and if no option --no_vorlume run sbl-vorlume-pdb.exe. It also extracts the coloring information, either from the PDB file or from the vorlume output file (depending on the chosen coloring mode).
##                            Input parameters : - ifile (str : path to a .txt file) : each line is organized as follows : path/to/pdbfile (intervor_partnerid, chain, MISA_id, tag) (...) (cf. User Manual for more details)
##                                               - idir (str : path to a directory)  : directory where to store intervor output files (or to look for them if they're already provided)
##                                               - run_intervor (bool) : if True, intervor is recomputed on each pair of chain of interest, according to ifile
##                                               - vdir (str : path to a directory) : directory where to store vorlume output files (or to look for them if they're already provided)
##                                               - run_vorlume (bool) : if True, vorlume is recomputed for each pdbfile.
##                                               - verbose (int) : int between 0 (no verbosity) and 3 (max verbosity).
##                                               - p (str) : str between 1 and 5 for the occupancy-policy
##                       }
class MISA_preprocessor:
    
    ## \name Parse .txt ifile
    ## @{
    
    ## Default constructor
    def __init__(self, ifile, idir, pdir, run_intervor, vdir, run_vorlume, verbose, p):
        self.ifile          = ifile
        self.idir           = idir # where to store/ look for intervor output files
        self.pdir           = pdir
        self.run_intervor   = run_intervor # bool
        self.vdir           = vdir # where to store/ look for vorlume output files
        self.run_vorlume    = run_vorlume # bool
        self.verbose        = verbose # int between 0 and 3 
        self.p              = p # occupancy policy, str between '1' and '5'        
    
    ## Parse the ifile and return four python dictionaries file_specs, bound_pdb_complexes and pdb_id2path
    ## file_specs[('6yla', 'b')] = [('A', 'H', 'heavy', 'heavychain'), ('A', 'L', 'light', 'lightchain') ('spike', 'E', 'rbd', 'rbm')... ], with bound_status = 'b' (for 'bound') if there is more than one different intervor_partner (here 'spike' and 'A' on the corresponding line of ifile, and bound_status = 'u' otherwise.
    ## bound_pdb_complexes['6yla'] = [{'antibody': 'HL', 'rbd' : 'E'},{'antibody': 'BC', 'rbd' : 'A'}...] (to handle cases when the same .pdb file contains several complexes)
    ## unbound_pdb_complexes['xxxx'] = [{'antibody': EF},{'antibody': LM}...]
    ## pdb_id2path['6lzg'] = '../data/pdb-data/6lzg.pdb'
    ## windows['rbd_0'] = (410, 523)
    def parse_txt(self):
        if self.verbose in [1,3]:
            print("Parsing ifile")
        file_specs            = defaultdict(list) 
        bound_pdb_complexes   = defaultdict(list)
        unbound_pdb_complexes = defaultdict(list)
        pdb_id2path           = {}
        windows               = defaultdict(list) 
        # Parse the .txt ifile as described if the header
        with open(self.ifile, 'r') as ifile:
            lines = ifile.readlines()
            try:
                assert len(lines) > 0   
            except:
                print('Problem in the reading of the ifile')
                sys.exit()
            for line in lines:
                if not re.search("^#", line): # Comment
                    re_window = re.compile("\[([\w, -._]+)\]") 
                    rem = re_window.search(line)
                    if rem:
                        if self.verbose in [1,3]:
                            print('window found ', rem.group(1))
                        window_spec     = rem.group(1) # 'MISA_id (begin_idx_1, end_idx_1) (begin_idx_2, end_idx_2)...'
                        MISA_id_window  = re.findall("^[\w\.\-\_\/]+", window_spec)[0] # MISA_id associated to the window
                        list_subwindows = re.findall("\((\s*[\d]+[\s,-]+[\d]+\s*)\)", window_spec) # [ 'begin_idx_1, end_idx_1', 'begin_idx_2, end_idx_2', ...] 
                        re_subwindow    = re.compile("(\d+)[\s\-\,]+(\d+)")
                        for subwindows in list_subwindows: # 'begin_idx_1, end_idx_1'
                            (begin_idx, end_idx) = (int(re_subwindow.search(subwindows).group(1)), int(re_subwindow.search(subwindows).group(2)))
                            windows[MISA_id_window].append((begin_idx, end_idx))
                    else: # Either a window spec, or an intervor spec on a line
                        pdbfile_match = re.findall("^[\w\/\.\-\_]+", line) # Handle blank lines
                        if len(pdbfile_match) > 0:
                            if self.verbose in [1,3]:
                                print('file spec found in ',line)
                            file_specs, pdb_id2path, bound_pdb_complexes, unbound_pdb_complexes = self.process_spec_file_line(pdbfile_match, line, file_specs, pdb_id2path, bound_pdb_complexes, unbound_pdb_complexes)
        if self.verbose in [1,3]:
            print('Results of the parsing of the ifile')
            print('The windows found are :', windows)
            print('The file specifications found are :', file_specs)
            print('The correspondence between pdbid and path to the corresponding files are', pdb_id2path)
        return file_specs, bound_pdb_complexes, unbound_pdb_complexes, pdb_id2path, windows
    
    ## Extract the spec data from a line of the ifile
    def process_spec_file_line(self, pdbfile_match, line, file_specs, pdb_id2path, bound_pdb_complexes, unbound_pdb_complexes):
        if self.verbose in [1, 3]:
            print('Processing :', pdbfile_match)
        pdbfile         = pdbfile_match[0]
        pdbid           = pdbfile.split('/')[-1].split('.pdb')[0]
        list_tuples     = re.findall("\(\s*([\w\s,\-\_]+)\s*\)", line)
        new_pdb_complex = defaultdict(list)
        misa_chain_ids  = {} # misa_chain_ids[chain_name] = misa_chain_id
        for i,tple_str in enumerate(list_tuples):
            # splitted_tuple = tple_str.split(', ') 
            splitted_tuple = re.findall('[\w\-\.\_]+', tple_str) # [intervor_partner_id, chain_name, MISA_id, tag]
            new_pdb_complex[splitted_tuple[2]].append(splitted_tuple[1])
            misa_chain_ids[splitted_tuple[1]] = splitted_tuple[2] + "_" + str(new_pdb_complex[splitted_tuple[2]].index(splitted_tuple[1])) # antibody_0
        bound_status = 'u' # Default is unbound
        if len(new_pdb_complex.keys()) >= 2: # bound structures, because they are two intervor partners
            bound_status = 'b'
        for i,tple_str in enumerate(list_tuples):
            # splitted_tuple = tple_str.split(', ') # [intervor_partner_id, chain_name, MISA_id, tag]
            splitted_tuple = re.findall('[\w\-\.\_]+', tple_str) # [intervor_partner_id, chain_name, MISA_id, tag]
            splitted_tuple.append(misa_chain_ids[splitted_tuple[1]]) # We add the more specific MISA_id
            file_specs[(pdbid,bound_status)].append(tuple(splitted_tuple))
        for key,val in new_pdb_complex.items():
            new_pdb_complex[key] = "".join(val)
        pdb_id2path[pdbid] = pdbfile
        if bound_status == 'b':
            bound_pdb_complexes[pdbid].append(new_pdb_complex)
        else:
            unbound_pdb_complexes[pdbid].append(new_pdb_complex)
        return file_specs, pdb_id2path, bound_pdb_complexes, unbound_pdb_complexes
    ## @}
    ## \name Run Intervor and Vorlume
    ## @{

    ## Run sbl-intervor-ABW-atomic.exe on all bound files
    def run_intervor_calculation(self, file_specs, bound_pdb_complexes, pdb_id2path):
        bound_files   = [pdbid for (pdbid,bound_status) in file_specs.keys() if bound_status == 'b']
        if self.verbose in [1,3]:
            print('files containing bound structures are', bound_files)
        try:
            assert set(list(bound_pdb_complexes.keys())) == set(bound_files)
        except:
            pdb.set_trace()
        for pdbid in bound_files:
            for pdb_complex in bound_pdb_complexes[pdbid]:
                intervor_partners = list(pdb_complex.keys())
                self._run_intervor_calculation(pdb_id2path[pdbid], pdb_complex[intervor_partners[0]], pdb_complex[intervor_partners[1]])

    ## Call to sbl-intervor-ABW-atomic.exe
    def _run_intervor_calculation(self, pdbfile, chain_intervor_partner_A, chain_intervor_partner_B):
        exe = shutil.which('sbl-intervor-ABW-atomic.exe')
        try:
            assert exe != None
        except:
            print('sbl-intervor-ABW-atomic.exe not in PATH')
        cmd = "%s -f %s -P %s -P %s --output-prefix -p %s --directory %s --verbose %s --bsa" % (exe, pdbfile, chain_intervor_partner_A, chain_intervor_partner_B, self.p, self.idir, str(self.verbose))
        if self.verbose in [1,3]:
            print(cmd)
        os.system(cmd)
    
    
    ## Run sbl-vorlume-pdb.exe on all files
    def run_vorlume_calculation(self, misa_id2intervor_partners, pdb_id2path):
        exe = shutil.which('sbl-vorlume-pdb.exe')
        try:
            assert exe != None
        except:
            print('sbl-vorlume-pdb.exe not in PATH')
        for list_indiv_partners in misa_id2intervor_partners.values():
            for pdbid, chains in list_indiv_partners:
                #output_prefix = 'pdbid_%s_chains_%s' % (pdbid, chains)
                #cmd = "%s -f %s --load-chains %s -o %s -p %s --directory %s --verbose %s" %(exe, pdb_id2path[pdbid], chains, output_prefix, self.p, self.vdir, str(self.verbose))
                cmd = "%s -f %s --load-chains %s --output-prefix -p %s --directory %s --verbose %s" %(exe, pdb_id2path[pdbid], chains, self.p, self.vdir, str(self.verbose))
                if self.verbose in [1,3]:
                    print(cmd)
                os.system(cmd)


    ## Create a map between the misa_ids and the associated misa_chain_ids
    def extract_misa_chain_ids(self, file_specs):
        self.misa_id2misa_chain_ids = defaultdict(set) # misa_id2misa_chain_ids['antibody'] = ['antibody-A0','antibody-A1']
        for value in file_specs.values(): # value = [('A', 'H', 'antibody', 'heavychain', 'antibody_0'), ('A', 'L', 'antibody', 'lightchain', 'antibody_1') ('B', 'E', 'rbd', 'rbm', 'rbd_0')... ]
            # First we gather all the MISA_id associated to each intervor partner
            for chain_spec in value: # ('A', 'H', 'antibody', 'heavychain', 'antibody-A0')
                self.misa_id2misa_chain_ids[chain_spec[2]].add(chain_spec[4])
                
    ## If the provided windows are provided with the MISA id instead of the MISA chain id, the window is attributed to every chain composing the MISA id
    def adapt_windows(self, windows):
        original_window_ids = list(windows.keys())
        for window_id in original_window_ids:
            for misa_id, misa_chain_ids in self.misa_id2misa_chain_ids.items():
                if window_id == misa_id: # If the window id is one of the MISA id (and thus not a MISA chain id, as it should be)
                    for misa_chain_id in misa_chain_ids:
                        windows[misa_chain_id] = windows[misa_id] # We attribute the window to every misa_chain_id associated to this misa_id
        return windows
                
                
    ## Select only the complete complexes for the vorlume computation
    def valid_vorlume_complexes(self, file_specs, bound_pdb_complexes, unbound_pdb_complexes):
        if self.verbose in [1, 3]:
            print('Extracting valid complexes for the vorlume computation')
        
        # Then, for each intervor partner, gather all the "individual complexes" corresponding to him. 
        # For example, if the intervor partner is 'A', it will be all the couple of heavy-light chains
        misa_id2intervor_partners = defaultdict(list)
        for misa_id in self.misa_id2misa_chain_ids: 
            for pdbid, list_pdb_complex in bound_pdb_complexes.items():
                for pdb_complex in list_pdb_complex:
                    # pdb_complex = {'antibody': 'HL', 'rbd' : 'E'}
                    for misa_id_complex, chains in pdb_complex.items():
                        print('misa_id_complex', misa_id_complex)
                        print('chains', chains)
                        if misa_id_complex == misa_id:
                            print('equal',misa_id,chains)
                            misa_id2intervor_partners[misa_id].append((pdbid, chains))
            for pdbid, list_pdb_complex in unbound_pdb_complexes.items():
                for pdb_complex in list_pdb_complex:
                    # pdb_complex = {'antibody': 'HL', 'rbd' : 'E'}
                    for misa_id_complex, chains in pdb_complex.items():
                        if misa_id_complex == misa_id:
                            misa_id2intervor_partners[misa_id].append((pdbid, chains))

        
        # For each misa_id, we keep only the complete individual complexes (we filter thus by the maximal number of chains among the different individual complexes
        # For the intervor partner, if there was a file containing only the heavy chain, we wouldn't keep it for the vorlume calculation
        for misa_id in self.misa_id2misa_chain_ids:
            max_number_of_chain = 0
            for indiv_partner in misa_id2intervor_partners[misa_id]:
                if len(indiv_partner[1]) > max_number_of_chain:
                    max_number_of_chain = len(indiv_partner[1])
            misa_id2intervor_partners[misa_id] = [indiv_partner for indiv_partner in misa_id2intervor_partners[misa_id] if len(indiv_partner[1]) == max_number_of_chain]
        with open('%s/misa_id2intervor_partners.txt' % self.vdir, 'w') as f:
            print(misa_id2intervor_partners, file=f)
        return misa_id2intervor_partners
        
          
    def parse_intervor_output(self, bound_pdb_complexes, pdb_id2path):
        # Parse the intervor output in the self.idir directory
        intrvr_parser = shutil.which('sbl-intervor-ABW-atomic-interface-string.py')
        try:
            assert intrvr_parser != None
        except:
            print('sbl-intervor-ABW-atomic-interface-string.py not found in your PATH')
            sys.exit()
        for pdbid, pdb_complexes in bound_pdb_complexes.items(): # '6yla', [{'A':'CD','B':'D'},{...},...]
            for pdb_complex in pdb_complexes:
                cmd = "%s -f %s -p %s -q %s -d %s -m %s -o %s" % (intrvr_parser, pdb_id2path[pdbid], pdb_complex[list(pdb_complex.keys())[0]], pdb_complex[list(pdb_complex.keys())[1]], self.idir, 'ABW', self.pdir)
                if self.verbose in [1,3]:
                    print(cmd)
                os.system(cmd)
            
    ## @}
    ## \name Run the parsing from all the input data
    ## @{

    ## Parse ifile, parse intervor output data if --no_intervor, otherwise intervor ouput data are (re)computed
    def run(self):
        file_specs, bound_pdb_complexes, unbound_pdb_complexes, pdb_id2path, windows = self.parse_txt()
        self.extract_misa_chain_ids(file_specs)
        windows = self.adapt_windows(windows)
        if self.run_intervor:
            if self.verbose in [1,3]:
                print('running intervor')
            self.run_intervor_calculation(file_specs, bound_pdb_complexes, pdb_id2path)
        if self.run_vorlume:
            if self.verbose in [1,3]:
                print('running vorlume')
            misa_id2intervor_partners = self.valid_vorlume_complexes(file_specs, bound_pdb_complexes, unbound_pdb_complexes)
            self.run_vorlume_calculation(misa_id2intervor_partners, pdb_id2path)
        self.parse_intervor_output(bound_pdb_complexes, pdb_id2path)
        return file_specs, bound_pdb_complexes, pdb_id2path, windows
    
    ## @}
#######################################################################################
##\sbl_add_package_main_class{Multiple_interface_string_alignment, SBL::Multiple_interface_string_alignment::Alignment_tools;
##                            To realign the homologous chains with a different numbering, and to reindex them
##                            Input parameters : 
##                      }
class Alignment_tools:
    
    ## \name Init method
    ## @{
    def __init__(self):
        return
    ## @}

#######################################################################################
##\sbl_add_package_main_class{Multiple_interface_string_alignment, SBL::Multiple_interface_string_alignment::Chain_instances;
##                            To realign the homologous chains with a different numbering, and to reindex them
##                            Input parameters : 
##                      }
class Chain_instances:
    
    ## \name Init method
    ## @{
    def __init__(self, verbose):
        self.S = [] # a list of dict, S[chain_index][k] = k-th residues from the i-th chain       
        self.verbose = verbose
        
        
    def fill_sequences(self, extreme_indexes, header):
        min_id, max_id = extreme_indexes
        for chain_index, pdbfile in enumerate(header['pdbfile']):
            chain_residues = {} # A dic {resid:resname} containing only the resids included in extreme_indexes
            if self.verbose in [1,3]:
                print('get_present_and_missing_res for %s' % header['name'][chain_index])
            p = PDBParser(QUIET=True)
            structure = p.get_structure('structure', pdbfile)
            for residue in Selection.unfold_entities(structure[0][header['chain'][chain_index]], 'R'):
                if residue.id[0] == ' ' and residue.id[1] >= min_id and residue.id[1] <= max_id: # res.id[0] == ' ' <=> not an heteroresidue
                    chain_residues[residue.id[1]] = Polypeptide.index_to_one(Polypeptide.three_to_index(residue.get_resname())) # present_res_names[111] = A
            for residue in structure.header['missing_residues']:
                if residue['chain'] == header['chain'][chain_index] and residue['ssseq'] >= min_id and residue['ssseq'] <= max_id: # If the residue is part of the right chain, and is part of the portion of sequence of interest
                    if residue['insertion'] != None: # If it was replaced, it's a present residue
                        chain_residues[residue['ssseq']] = Polypeptide.index_to_one(Polypeptide.three_to_index(residue.get_resname()))
                        
            # The explicit information for the missing residues doesn't include the residues outside the pdbfile_min_res and the pdbfile_max_res from the .pdb file. 
            # Thus, we append to the missing res all the residues between pdbfile_min_res and min_id, and the residues between pdbfile_max_res and max_id
            try:
                pdbfile_min_res, pdbfile_max_res = min(list(chain_residues.keys())), max(list(chain_residues.keys()))
            except: # No present residue
                print('Error for %s' % str(header['name'][chain_index]), 'it will create error in the following calculations, please remove it from the ifile')
            
            header['resolution'][chain_index] = structure.header['resolution']
            if self.verbose in [1,3]:
                print('The present residues in %s are ' % header['chain'][chain_index], chain_residues)
            self.S.append(chain_residues)

        return header
    ## @}
    
#######################################################################################
##\sbl_add_package_main_class{Multiple_interface_string_alignment, SBL::Multiple_interface_string_alignment::Interface_instances_sided;
##                            Contains the interface on the side of each chain of one MISA
##                            Input parameters : 
##                      }
class Interface_instances_sided:
    
    ## \name Init method
    ## @{
    def __init__(self, pdir, verbose):
        self.pdir    = pdir # Directory containing the output of the parsing of intervor
        self.I       = [] # List of dict I[chain_index][k] = One-letter code for the amino acid if the k-th amino acids from the i-th chain is part of the interface, None otherwise
        self.verbose = verbose
    
    # Return the extreme indexes of the interface for display purpose
    def compute_interface(self, pdbid, chain, bound_status):
        self.I.append({}) # A new dictionary for the chain
        if bound_status: # If bound == True
            res_index, res_names = self.extract_interface(pdbid, chain)
            for chain_index,resid in enumerate(res_index) :
                self.I[-1][resid] = res_names[chain_index] # The value will be updated later
            return( min(res_index), max(res_index) )
        return (0, 0)
        
    def extract_interface(self, pdbid, chain):
        with open("%s/%s_%s_interface_code.txt" %(self.pdir, pdbid, chain), 'r') as icfile:
            sequence           = icfile.readline()
            interface_sequence = re.sub("-","",sequence)
            res_names          = list(interface_sequence)
            res_names          = [res_name for res_name in res_names if res_name.isalpha()]
                
        with open("%s/%s_%s_interface_resids.txt" %(self.pdir, pdbid, chain), 'r') as irfile:
                res_index = irfile.readline().split(" ")
        res_index = [int(res_id) for res_id in res_index]
        try:
            assert len(res_index) == len(res_names)
        except:
            pdb.set_trace()
        return res_index, res_names
        
    ## @}
    
#######################################################################################
##\sbl_add_package_main_class{Multiple_interface_string_alignment, SBL::Multiple_interface_string_alignment::Interface_strings;
##                            Contains the character string of each chain of one MISA
##                            Input parameters : 
##                      }
class Interface_strings:
    
    ## \name Init method
    ## @{
    def __init__(self, verbose):
        self.i_string = [] # List of dict i_string[chain_index][k] = One-letter code for the amino acid if the k-th amino acids from the i-th chain is part of the interface, dash otherwise
        self.verbose  = verbose
        
    ## Test the identity in the display of two chains
    def is_equal(self, chain_index_1, chain_index_2):
        for resid in self.i_string[chain_index_1].keys():
            if self.i_string[chain_index_1][resid] != self.i_string[chain_index_2][resid]:
                return False
        return True
        
    ## @}
    
#######################################################################################
##\sbl_add_package_main_class{Multiple_interface_string_alignment, SBL::Multiple_interface_string_alignment::Interface_pool;
##                            Contains the consensus interface
##                            Input parameters : 
##                      }
class Interface_pool:
    
    ## \name Init method
    ## @{
    def __init__(self, verbose):
        self.P       = {} # dictionary containing the consensus interface : for each k part of the interface index, P[k] returns the one letter code of the most frequent residue at this position (and in case of tie, the first in alphabetical ordering)
        self.verbose = verbose
    
    def compute_consensus_interface(self, interface_instances_sided):
        aa_occurence = defaultdict(list) # record the occurence of the different resnames at each position of the interface
        for I_i in interface_instances_sided.I: # I_i is the interface_instance_side of one chain : it's a dict, indexed by the resid and containing the corresponding resname
            for resid, resname in I_i.items():
                aa_occurence[resid].append(resname)
        for resid in aa_occurence.keys(): # We record only the most frequent aa
            aminoacids = sorted(list(set(aa_occurence[resid])))
            self.P[resid] = max(aminoacids, key=aa_occurence[resid].count) # The most common aa at this position
                
        
    ## @}
    
#######################################################################################
##\sbl_add_package_main_class{Multiple_interface_string_alignment, SBL::Multiple_interface_string_alignment::MISA;
##                            Collection of Chain_instances, Interface_strings and Interface_instances_sided
##                            Input parameters : 
##                      }
class MISA:
    
    ## \name Init method
    ## @{
    def __init__(self, MISA_id, prefix, verbose, pdir, windows=None):
        self.initialize_header(MISA_id, prefix, windows) # self.header = dict containing global informations, such as the MISA_id
        self.chain_instances           = Chain_instances(verbose)
        self.interface_instances_sided = Interface_instances_sided(pdir, verbose)
        self.interface_string          = Interface_strings(verbose)
        self.interface_pool            = Interface_pool(verbose)
        self.verbose                   = verbose # Verbosity (int) between 0 and 3
        
        ## Following fields are completed during the coloring :
        
        self.coloring_value            = [] # A list of dict, one for each chain, containing the coloring value (numerical)

   
    def initialize_header(self, MISA_id, prefix, windows):
       # Global information concerning all the chains
        self.header                    = defaultdict(list)
        self.header['MISA_id']         = MISA_id # 'rbd_0'
        self.header['prefix']          = prefix # Prefix for the output filenames
        self.header['windows']         = windows # [] or [(min_idx, max_idx), ...]
        self.header['extreme_indexes'] = [float('inf'),float('-inf')] # min_id and max_id among all the chains from the MISA. Computed later.
   
   
    def update_header(self, bound_status, pdbid, spec, pdbfile):
       # Values specific to each chain
       # self.header['bound'][chain_index] = bound_status of the i-th chain
       
        self.header['bound'].append(bound_status) # A flag to record if the structure is bound : default = No
        self.header['pdbid'].append(pdbid) # '6yla'
        #self.intervor_partner_id = spec[0]
        self.header['pdbfile'].append(pdbfile)  
        self.header['chain'].append(spec[1])
        self.header['tag'].append(spec[3]) 
        #self.header['MISA_id'].append(spec[4])     
        self.header['name'].append("%s-%s-%s" %(self.header['tag'][-1], self.header['pdbid'][-1], self.header['chain'][-1]))
        self.header['resolution'].append(0.0) # in Angstrom : initialized later
    
    
    ## Record the extreme resids at the interface, among all the chains of the MISA
    def update_extreme_indexes(self, min_id, max_id):
        if self.header['extreme_indexes'][0] > min_id:
            self.header['extreme_indexes'][0] = min_id
        if self.header['extreme_indexes'][1] < max_id:
            self.header['extreme_indexes'][1] = max_id
        print('new_indexes for %s' % self.header['name'][-1], self.header['extreme_indexes'])
                
    
    ## Compute the extreme indexes, which are the minimum from the min_val of each chain, and the maximum of the max_dix of each chain
    def apply_windows(self):
        if self.header['windows'] != None:
        #if len(self.header['windows']) == 0:
            if self.verbose in [1,3]:
                print('windows found for %s' % self.header['MISA_id'], self.header['windows'])
            all_min_indexes, all_max_indexes = list(zip(*self.header['windows'])) # Zip allow to gather all the min (resp. max) indexes from self.window in a single tuple
            self.header['extreme_indexes'] = [min(all_min_indexes), max(all_max_indexes)]
        else:
            if self.verbose in [1,3]:
                print('no windows found for %s' % self.header['MISA_id'])
            self.header['windows'] = [tuple(self.header['extreme_indexes'])] # If no restriction on the display of the residues, we print from the min index up to the max index
        
        
    def add_chain(self, spec, bound_status, pdbid, pdbfile):
        self.update_header(bound_status, pdbid, spec, pdbfile)
        min_id, max_id = self.interface_instances_sided.compute_interface(pdbid, spec[1], bound_status) # spec[1] = chain name ('E')
        # The extreme indexes are used to display the interface : it doesn't make any sense to consider unbound structures to define it
        if bound_status:
            self.update_extreme_indexes(min_id, max_id)
        
    
    def remove_chain_by_index(self, chain_index):
        assert chain_index < len(self.header['name'])
        for list_of_chains in [self.chain_instances.S, self.interface_instances_sided.I, self.interface_string.i_string]:
            print('removing chain_index %s' % str(chain_index))
            try:
                list_of_chains.pop(chain_index)
            except:
                pdb.set_trace()
        for key in self.header.keys():
            if key not in ['MISA_id', 'windows', 'extreme_indexes', 'prefix']:
                try:    
                    self.header[key].pop(chain_index)
                except:
                    pdb.set_trace()
    
    def create_one_istring(self, chain_index, list_to_display_resids):
        chain_istring = {'italic':[]} # A dictionnary containing on one hand the list of the italicized residues (at the index 'italic'), and the html_string associated to each residue, indexed by their residue-index in the cristal
        if self.verbose in [1,3]:
            print('create i-string representation for %s' % self.header['name'][chain_index])
        for resid in list_to_display_resids:
            # If the residue is part of the consensus interface :
            if resid in self.interface_pool.P.keys():
                consensus_resname = self.interface_pool.P[resid]
                
                # If the resid is present in the cristal
                if resid in self.chain_instances.S[chain_index].keys():
                    cristal_resname  = self.chain_instances.S[chain_index][resid]

                    # If it corresponds to the consensus residue, we display it in uppercase
                    if cristal_resname == consensus_resname:
                        chain_istring[resid] = cristal_resname
                    
                    # Otherwise we display it in lowercase
                    else :
                        chain_istring[resid] = cristal_resname.lowercase()
                    
                    # If the residue is not part of the cristal interface, we display it italicized
                    # Since the <i> tag must surround the color tag, added later, we simply store the list of residues to italicize 
                    if resid not in self.interface_instances_sided.I[chain_index].keys(): 
                        chain_istring['italic'].append(resid)
                else:
                    chain_istring[resid] = '*'
                        
            # If the residue is not part of the consensus interface :
            else:
                # If the residue does exist, we use a '-' dash
                if resid in self.chain_instances.S[chain_index].keys():
                    chain_istring[resid] = '-'
                # Otherwise, we use a '_' for a missing residue
                else:
                    chain_istring[resid] = '_'  
                        
        self.interface_string.i_string.append(chain_istring)    
            
    
    def create_all_istring(self):        
        set_to_display_resids = set([]) # All the residue indexes that will be displayed
        for windows_tuple in self.header['windows']:
            for resid in range(windows_tuple[0], windows_tuple[1] + 1):
                set_to_display_resids.add(resid)
        list_to_display_resids = sorted(list(set_to_display_resids))
        for i, chain_name in enumerate(self.header['chain']):
            self.create_one_istring(i, list_to_display_resids)
    
    
    def process(self):
        self.apply_windows()
        self.interface_pool.compute_consensus_interface(self.interface_instances_sided) # Extract the consensus interface
        header = self.chain_instances.fill_sequences(self.header['extreme_indexes'], self.header) # The header is filled with the resolution
        self.create_all_istring()   
    
    
     ## Test a partial equality between two chains from the same MISA, in order to test if their display is the same. Two chains have the same display if they have the same i-string values
    def is_equal(self, record2):
        """
        # A partial equality, necessary and sufficient for the output of both records to have an identical display
        if (self.bound == record2.bound) and (set(self.missing_res) == set(record2.missing_res)) and (self.diff_interface_res == record2.diff_interface_res) and (self.diff_interface_resnames == record2.diff_interface_resnames) and (self.res_interface_seq == record2.res_interface_seq) and (self.res_interface_index == record2.res_interface_index) and (self.coloring_value == record2.coloring_value):
            if self.verbose in [1,3]:
                print('%s and %s have the same display' %(self.name, record2.name))
            return True
        if self.verbose in [1,3]:
            print('%s and %s have the different displays because :' %(self.name, record2.name))
            if self.MISA_id != record2.MISA_id:
                print('%s MISA_id = %s while %s MISA_id = %s' %(self.name, self.MISA_id, record2.name, record2.MISA_id))
            if self.bound != record2.bound:
                print('%s bound_status = %s while %s bound_status = %s' %(self.name, self.bound, record2.name, record2.bound))
            if set(self.missing_res) != set(record2.missing_res):
                print('%s missing residues are :' % self.name, self.missing_res, 'while %s missing residues are :' % record2.name, record2.missing_res)
            if self.diff_interface_res != record2.diff_interface_res:
                print('%s present residues, recorded as interface residues in the consensus interface, but not in this file :' % self.name, self.diff_interface_res, 'while %s present residues, recorded as interface residues in the consensus interface, but not in this file :' % record2.name, record2.diff_interface_res)
            if self.diff_interface_resnames != record2.diff_interface_resnames:
                print('names of the %s present residues, recorded as interface residues in the consensus interface, but not in this file :' % self.name, self.diff_interface_resnames, 'while names of the %s present residues, recorded as interface residues in the consensus interface, but not in this file :' % record2.name, record2.diff_interface_resnames)
            if self.res_interface_seq != record2.res_interface_seq:
                print('names of the %s residues at the interface :' % self.name, self.res_interface_seq, 'while name of the %s residues at the interface :' % record2.name, record2.res_interface_seq)
            if self.res_interface_index != record2.res_interface_index:
                print('%s residues index at the interface :' % self.name, self.res_interface_index, 'while %s residues index at the interface :' % record2.name, record2.res_interface_index)
            if self.coloring_value != record2.coloring_value:
                print('%s coloring_value :' %self.name, self.coloring_value, 'while %s coloring_value :' %record2.name, record2.coloring_value)
        return False
        """
        
    ## @}

########################################################################################

class MISA_constructor:
    
    def __init__(self, pdir, idir, verbose, prefix,to_renumber, file_specs, bound_pdb_complexes, pdb_id2path, windows):
        self.pdir, self.idir     = pdir, idir
        self.verbose             = verbose
        self.prefix              = prefix
        self.to_renumber         = to_renumber  # ['rbd', 'ace2'...] list with the MISA_id requiring an alignment because for each of them, the chains composing it don't share the same numbering. If it's empty, we replace it by an empty list.
        self.file_specs          = file_specs
        self.bound_pdb_complexes = bound_pdb_complexes
        self.pdb_id2path         = pdb_id2path # pdb_id2path['6lzg'] = '../data/pdb-data/6lzg.pdb'
        self.windows             = windows # windows['rbd'] = (410, 503)
        self.all_MISA            = {} # all_MISA['A1'] = MISA_id_group_processor('A1') To record all the MISA_id_group_processor : allow to gather pdb_complex structure by same chain_ID
        self.all_MISA_ids  = [] # ['rbd', 'ace2']

    
    ## Gather all the chain by the relevant MISA_id 
    def gather_chains_by_MISA_id(self):
        for (pdbid, bound_status), list_spec in self.file_specs.items():
            if bound_status == 'b':
                bound_status = True
            else:
                bound_status = False
            for spec in list_spec:
                MISA_id = spec[4] # To check
                if MISA_id not in self.all_MISA.keys(): # First time this MISA_id is encountered
                    if MISA_id in self.windows.keys(): # If a windows was provided for the MISA_id
                        self.all_MISA[MISA_id] = MISA(MISA_id, self.prefix, self.verbose, self.pdir, self.windows[MISA_id])
                    else:
                        self.all_MISA[MISA_id] = MISA(MISA_id, self.prefix, self.verbose, self.pdir, None)                
                self.all_MISA[MISA_id].add_chain(spec, bound_status, pdbid, self.pdb_id2path[pdbid])
                
                
    def run(self):
        self.gather_chains_by_MISA_id()
        for MISA in self.all_MISA.values():
            MISA.process()
        return self.all_MISA



