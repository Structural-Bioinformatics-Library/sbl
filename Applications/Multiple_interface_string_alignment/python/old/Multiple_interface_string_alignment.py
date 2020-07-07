import os, sys
import re
import numpy as np
import pandas as pd
import math as math
from collections import defaultdict
import shutil
import pdb
import pickle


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
class MISA_input_specification_parser:
    
    ## \name Parse .txt ifile
    ## @{
    
    ## Default constructor
    def __init__(self, ifile, idir, run_intervor, vdir, run_vorlume, verbose, p):
        self.ifile          = ifile
        self.idir           = idir # where to store/ look for intervor output files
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
        
        
    ## @}
    ## \name Run the parsing from all the input data
    ## @{

    ## Parse ifile, parse intervor output data if --no_intervor, otherwise intervor ouput data are (re)computed)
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
    def __init__ (self):
        return
    ## @}
    
########################################################################################

##\sbl_add_package_main_class{Multiple_interface_string_alignment, SBL::Multiple_interface_string_alignment::Intervor_output_parser ,
##                            An intermediary class to record the output(s) of intervor on a file (so possibly on several complexes)
##                            Input parameters:
##                              - pdbid (str) (example : '6lzg')
##                              - list_specs (list of five-tuples) : [('A', 'H', 'antibody', 'heavychain', 'antibody-A0'), ('A', 'L', 'antibody', 'lightchain', 'antibody-A1') ('B', 'E', 'rbd', 'rbm', 'rbd-B0')... ]
##                       }

# Intervor_output_parser will be denoted as IOP
class Intervor_output_parser:
    
    ## \name Init method
    ## @{
    def __init__(self, pdbid, list_specs):
        self.bound = False # A flag to record if the structure is bound : default = No
        self.pdbid = pdbid # '6yla'
        self.bound_pdb_complexes = [] # [{'antibody': 'HL', 'rbd' : 'E'}, {'antibody': 'BC', 'rbd' : 'A'}] (6yla.pdb contains two homologous complexes)
        self.chainid2chain = defaultdict(list) # chainid2chain['antibody-A0'] = ['H','B']
        self.chain2chainid = defaultdict(list) # chain2chainid['H'] = 'antibody-A0'
        #self.chain2intervor_partner = {} # chain2intervor_partner['H'] = (A, heavy)
        self.chain2tag = {} # chain2tag['H'] = 'heavychain'
        self.chain2record = {} # chain2record['H'] = Chain_record_for_interface_string(...)
        for spec in list_specs: # spec = (intervor_partner_id, chain_name, MISA_id, tag, MISA_id)
            self.chainid2chain[spec[4]].append(spec[1])
            self.chain2tag[spec[1]] = spec[3]
            self.chain2chainid[spec[1]] = spec[4] 
            #self.chain2intervor_partner[spec[1]] = (spec[0], spec[2])
    ## @}

########################################################################################

##\sbl_add_package_main_class{Multiple_interface_string_alignment, SBL::Multiple_interface_string_alignment::Chain_record_for_interface_string ,
##                            Record for a chain in a PDB file (bound or unbound). Also contains a map from residue to SSE type.
##                            Input parameters : - pdbid (str) (example : '6lzg')
##                                               - pdbfile (str) : path to a pdbfile (example : '../data/pdb-data/6lzg.pdb')
##                                               - chain (str) : chain name in the pdbfile (example : 'A')
##                                               - tag (str) : tag to append to the name of the chain for the displays (example : 'bound')
##                                               - res_interface_index (list of int) : id (= index) from the consensus present residues at the interface
##                                               - res_interface_seq (list of str) : the corresponding names of each of these residues, in one-letter code
##                                               - bound (bool) : if it corresponds to a bound structure (Default is False)
##                                               - verbose (int) : verbosity level (between 0 and 3)
##                           Other fields will be then created, including a map from the resid to the SSE (in the DSSP convention) or to the BSA / ASA
##                       }
class Chain_record_for_interface_string:
    
    ## \name Init method
    ## @{
    def __init__(self, pdbid, pdbfile, chain, MISA_id, tag, res_interface_index, res_interface_seq, bound, verbose):
        self.pdbid = pdbid # 6lzg
        self.bound = bound # Default is False
        self.pdbfile = pdbfile # ../data/pdb-data/6lzg.pdb
        self.chain = chain # A,B or C for 6vyb.pdb
        self.name = "%s-%s-%s" %(tag, pdbid, chain)
        self.MISA_id = MISA_id # 'rbd_0' for example
        self.sequence = "" # "-------K----L..."
        self.tag = tag # 'bound'
        self.resolution = 0.0 # in Angstrom : initialized later
        (self.min_id, self.max_id) = (min(res_interface_index), max(res_interface_index)) if len(res_interface_index)>0 else (1,1) # 333, 520
        self.res_interface_index = res_interface_index # [417, 425...]
        self.res_interface_seq = res_interface_seq # [A, L,..] (corresponding to res_interface_index
        self.missing_res, self.present_res_names = [], {} # [112, 118,...],  {'111':'S',...}
        #self.coloring_value = {} # coloring_value[resid] = character or float according to the coloring scheme chosen
        self.diff_interface_res, self.diff_interface_resnames = set([]), set([]) # If self.bound : record the residues that are not at the interface in this file, but that are part of the interface in other files. They'll be displayed in italic.
        self.verbose = verbose
        # Other fields will be initialized later :
        #self.coloring_value = {} # Associates to each resid its coloring value (depending from the coloring, it might be the BSA, the SSE ...
        #self.color = {} # Associates to each resid its color, in html format
    
    ## @}
    ## \name Create the string representation of the sequence at the interface, including the secondary structure
    ## @{
    
    ## Extend the sequence with "-", from the min of the min_id up to the max of the max_id of the MISA_id_group_processor, so all sequences from the same Group_Chain_id have the same length
    def complete_sequence(self, global_min_id, global_max_id): # So all the sequences have the same length
        to_append_before, to_append_after = self.min_id - global_min_id, global_max_id - self.max_id
        self.sequence = to_append_before * "-" + self.sequence + to_append_after * "-"

    ## Extract the present and the missing residues (in the range of interest) from the .pdb file
    def get_present_and_missing_res(self):
        if self.verbose in [1,3]:
            print('get_present_and_missing_res for %s' % self.name)
        p = PDBParser(QUIET=True)
        structure = p.get_structure('structure', self.pdbfile)
        present_res, missing_res = [], []
        present_res_names = {}
        for residue in Selection.unfold_entities(structure[0][self.chain], 'R'):
            if residue.id[0] == ' ' and residue.id[1] >= self.min_id and residue.id[1] <= self.max_id: # res.id[0] == ' ' <=> not an heteroresidue
                present_res_names[residue.id[1]] = Polypeptide.index_to_one(Polypeptide.three_to_index(residue.get_resname())) # present_res_names[111] = A
                present_res.append(residue.id[1])
        for residue in structure.header['missing_residues']:
            if residue['chain'] == self.chain and residue['ssseq'] >= self.min_id and residue['ssseq'] <= self.max_id: # If the residue is part of the right chain, and is part of the portion of sequence of interest
                if residue['insertion'] == None: # If it wasn't replaced, it's a missing residue
                    missing_res.append(residue['ssseq'])
                else: # Else it's part of the present residues
                    present_res_names[residue['ssseq']] = Polypeptide.index_to_one(Polypeptide.three_to_index(residue.get_resname()))
                    present_res.append(residue['ssseq'])
                    
        # The explicit information for the missing residues doesn't include the residues outside the pdbfile_min_res and the pdbfile_max_res from the .pdb file. 
        # Thus, we append to the missing res all the residues between pdbfile_min_res and self.min_id, and the residues between pdbfile_max_res and self.max_id
        try :
            pdbfile_min_res, pdbfile_max_res = min(list(present_res)), max(list(present_res))
            missing_res += [i for i in range(self.min_id, pdbfile_min_res) if self.min_id < pdbfile_min_res] + [i for i in range(pdbfile_max_res + 1, self.max_id) if pdbfile_max_res < self.max_id]
        except: # No present residue
            print('Error for %s' % str(self.name), 'it will create error in the following calculations, please remove it from the ifile')
        self.present_res_names, self.present_res, self.missing_res = present_res_names, present_res, missing_res
        self.resolution = structure.header['resolution']
        if self.verbose in [1,3]:
            print('The present residues in %s are ' % self.name, self.present_res_names)
            print('The missing residues in %s are ' % self.name, self.missing_res)

    ## Create the i-string representation, without the secondary structure
    def create_string_sequence(self, dic_consensus, global_min_id, global_max_id):
        if self.verbose in [1,3]:
            print('create i-string representation for %s' % self.name)
        self.min_id, self.max_id = global_min_id, global_max_id
        len_sequence = self.max_id - self.min_id
        sequence_as_list = ['-' for i in range(len_sequence + 1)]
        for i,res_id_idx in enumerate(self.res_interface_index):
            if res_id_idx >= global_min_id and res_id_idx <= global_max_id : # The window might exclude some residues
                try:
                    assert res_id_idx >= self.min_id
                except:
                    print('global_min_id (= %s) should be lower or equal to self.min_id (= %s)' % (str(global_min_id),str(self.min_id)))
                sequence_as_list[res_id_idx - self.min_id] = self.res_interface_seq[i]
            # Write down every missing res with '_'
        self.get_present_and_missing_res()
        for miss_res in self.missing_res:
            sequence_as_list[miss_res - self.min_id] = '_'

        # Update this notation with "*" for the missing residues at the interface
        try:
            assert len(set(self.missing_res).intersection(set(list(self.present_res)))) == 0
        except:
            print('some residues are both in the missing residues and in the present residues :', set(self.missing_res).intersection(set(list(self.present_res))))
        missing_res_interface = set(list(dic_consensus.keys())).intersection(set(self.missing_res))
        present_res_in_ref_interface = set(list(dic_consensus.keys())).intersection(set(list(self.present_res)))
        for miss_res_int in missing_res_interface:
            sequence_as_list[miss_res_int - self.min_id] = '*'

        # Display the present residues at the interface
        for pres_res_int in present_res_in_ref_interface: # There might be present residues in the reference interface which aren't present in the interface from this chain. We display them anyway, but in italic.
            if self.present_res_names[pres_res_int] == dic_consensus[pres_res_int]: # If this residue is the consensus residue : uppercase
                sequence_as_list[pres_res_int - self.min_id] = dic_consensus[pres_res_int]
            else: # If this residue isn't the consensus residue : _lowercase
                sequence_as_list[pres_res_int - self.min_id] = self.present_res_names[pres_res_int].lower()

        # For the files of bound structures only : to display in italic the residues that are part from the consensus interface but not part from the file interface
        if self.bound:
            self.diff_interface_res = set(present_res_in_ref_interface) - set(self.res_interface_index)
            self.diff_interface_resnames = set([self.present_res_names[resid] for resid in self.diff_interface_res])
        #if self.pdbid == '6m0j' and self.chain == 'E':
            #pdb.set_trace()
        self.sequence = "".join(sequence_as_list)

    ## Test a partial equality between two Chain_record_for_interface_string, in order to test if their display is the same
    def is_equal(self, record2):
        # A partial equality, necessary and sufficient for the output of both records to have an identical display
        if (self.MISA_id == record2.MISA_id) and (self.bound == record2.bound) and (set(self.missing_res) == set(record2.missing_res)) and (self.diff_interface_res == record2.diff_interface_res) and (self.diff_interface_resnames == record2.diff_interface_resnames) and (self.res_interface_seq == record2.res_interface_seq) and (self.res_interface_index == record2.res_interface_index) and (self.coloring_value == record2.coloring_value):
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
    ## @}
    
########################################################################################
##\sbl_add_package_main_class{Multiple_interface_string_alignment, SBL::Multiple_interface_string_alignment::MISA_id_group_processor ,
##                            Groups all chains sharing the same MISA chainid (= homologous chains) -- see paper, and process them as a batch.
##                            Input parameters:
##                              - MISA_id (str) the MISA_identifier, used (cf. the paper). Example 'rbd'
##                              - prefix (str) Prefix for the output filenames 
##                              - verbose (int) verbosity, between 0 and 3
##                              - window (2-tuple of int) : the range of aa to which the display of the aa from the chains of the MISA_id_group_processor index is restricted. Example (410, 503)
##                          }    

# MISA_id_group_processor will be denoted as MIGP 
class MISA_id_group_processor:
    
    ## \name Initialization of the different fields
    ## @{
    
    def __init__(self, MISA_id, prefix, verbose, odir, window=None):
        self.MISA_id = MISA_id # 'rbd_0'
        self.prefix = prefix # Prefix for the output filenames
        self.verbose = verbose # Verbosity (int) between 0 and 3
        self.odir    = odir
        self.window = window # [] or [(min_idx, max_idx), ...]
        self.extreme_indexes = (0,0) # min_id and max_id among all the Chain_record_for_interface_strings from all_records
        self.all_records = [] # [Chain_record_for_interface_string(...), Chain_record_for_interface_string(...),..]
        self.dic_consensus = {} # _{417 : ARG, 420 : LYS,...} <=> at position 417, ARG is the most frequent residue, at position 420 it's LYS ...
        

    ## Compute the extreme indexes, which are the minimum from the min_val of each chain, and the maximum of the max_dix of each chain
    def get_extreme_indexes(self):
        mins_id, maxs_id = [], [] # To record min_id and max_id from each record
        if self.window != None:
            if self.verbose in [1,3]:
                print('window found for %s' % self.MISA_id, self.window)
            all_min_indexes, all_max_indexes = list(zip(*self.window)) # Zip allow to gather all the min (resp. max) indexes from self.window in a single tuple
            self.extreme_indexes = (min(all_min_indexes), max(all_max_indexes))
        else:
            if self.verbose in [1,3]:
                print('no window found for %s' % self.MISA_id, self.window)
            for record in self.all_records:
                if len(record.res_interface_index) > 0: # Filter some degenerate cases where the whole interface is missing
                    mins_id.append(record.min_id)
                    maxs_id.append(record.max_id)
            self.extreme_indexes = (min(mins_id), max(maxs_id))
            self.window = [self.extreme_indexes] # If no restriction on the display of the residue, we print from the min index up to the max index
            
        
    ## Create a string representation for the sequence of each chain of the MIGP
    def create_string_sequences(self):
        for record in self.all_records:
            record.create_string_sequence(self.dic_consensus, self.extreme_indexes[0], self.extreme_indexes[1])
            
    ## Record the interface of every record
    def record_interfaces(self, odir):
        for record in self.all_records:
            with open(os.path.join("%s/raw-data" % self.odir, "%s-%s-interface.txt" %(record.pdbid, record.chain)), 'wb') as interface_file:
                pickle.dump(record.res_interface_index, interface_file)
            
            with open(os.path.join("%s/raw-data" % self.odir, "%s-%s-residues-names.txt" %(record.pdbid, record.chain)), 'wb') as residues_names_file:
                pickle.dump(record.present_res_names, residues_names_file)
    
########################################################################################
class MIGP_constructor:
    
    def __init__(self, pdir, idir, odir, verbose, prefix,to_renumber, file_specs, bound_pdb_complexes, pdb_id2path, windows):
        self.pdir, self.idir, self.odir = pdir, idir, odir
        self.verbose             = verbose
        self.prefix              = prefix
        self.to_renumber         = to_renumber  # ['rbd', 'ace2'...] list with the MISA_id requiring an alignment because for each of them, the chains composing it don't share the same numbering. If it's empty, we replace it by an empty list.
        self.file_specs          = file_specs
        self.bound_pdb_complexes = bound_pdb_complexes
        self.pdb_id2path         = pdb_id2path # pdb_id2path['6lzg'] = '../data/pdb-data/6lzg.pdb'
        self.windows             = windows # windows['rbd'] = (410, 503)
        self.all_iop             = [] # To record all the Intervor_output_parser -> intermediary step before converting them to MISA_id_group_processor
        self.all_MIGP            = {} # all_MIGP['A1'] = MISA_id_group_processor('A1') To record all the MISA_id_group_processor : allow to gather pdb_complex structure by same chain_ID
        self.all_MISA_ids  = [] # ['rbd', 'ace2']

        
    ## Extract the sequence at the interface for each chain of each file
    def extract_interfacial_amino_acids(self):
        if self.verbose in [1,3]:
            print('Extraction of the sequence at the interface for each chain')
        bound_files   = [pdbid for (pdbid,bound_status) in self.file_specs.keys() if bound_status == 'b']
        unbound_files = [pdbid for (pdbid,bound_status) in self.file_specs.keys() if bound_status == 'u']

        for pdbid in bound_files:
            iop = Intervor_output_parser(pdbid, self.file_specs[(pdbid,'b')])
            self.all_iop.append( self.parse_intervor_output(iop, self.bound_pdb_complexes) )


        self.gather_by_MISA_ids()
        
        self.create_dic_consensus()
        #self.record_dic_consensus()

        for pdbid in unbound_files:
            iop = Intervor_output_parser(pdbid, self.file_specs[(pdbid,'u')])
            self.create_unbound_MIGP(iop)


# Following functions are used to create Chain_record_for_interface_strings from Intervor_output_parser

    ## Create a Chain_record_for_interface_string from one chain of an Intervor_output_parser
    def create_record_from_res_index(self, iop, chain, res_index):
        # Select all the present residues among the residues listed in res_index
        if self.verbose in [1,3]:
            print('Create Chain_record for chain %s for pbdid %s' %(chain, iop.pdbid))
        #MISA_id = iop.chain2intervor_partner[chain][1]
        MISA_id  = iop.chain2chainid[chain]
        if MISA_id not in self.to_renumber:
            p = PDBParser(QUIET=True)
            structure = p.get_structure('structure', self.pdb_id2path[iop.pdbid])
            res_interface_index, res_interface_seq = [], []
            for resid in res_index:
                try: # if resid does exist
                    res = structure[0][chain][resid].get_resname()
                    res_interface_seq.append(Polypeptide.index_to_one(Polypeptide.three_to_index(res)))
                    res_interface_index.append(resid)
                except:
                    pass
            return Chain_record_for_interface_string(iop.pdbid, self.pdb_id2path[iop.pdbid], chain, MISA_id, iop.chain2tag[chain], res_interface_index, res_interface_seq, iop.bound, self.verbose)
        else: # TODO : Alignment
            return 

# For bound files, we use sbl-intervor-ABW-atomic-interface-string.py to extract interface
    
    ## Parse the output of sbl-intervor-ABW-atomic-interface-string.py to create a new Chain_record_for_interface_string
    def extract_interface(self, iop, chain):
        with open("%s/%s_%s_interface_resids.txt" %(self.pdir, iop.pdbid, chain), 'r') as file:
                res_index = file.readline().split(" ")
        res_index = [int(res_id) for res_id in res_index]
        iop.bound = True
        return self.create_record_from_res_index(iop, chain, res_index)


    ## Parse the output of intervor using sbl-intervor-ABW-atomic-interface-string.py, and return an Intervor_output_parser (iop) 
    def parse_intervor_output(self, iop, bound_pdb_complexes):
        # Parse the intervor output in the self.idir directory
        intrvr_parser = shutil.which('sbl-intervor-ABW-atomic-interface-string.py')
        try:
            assert intrvr_parser != None
        except:
            print('sbl-intervor-ABW-atomic-interface-string.py not found in your PATH')
            sys.exit()
        for pdb_complex in bound_pdb_complexes[iop.pdbid]: # {'A':'CD','B':'D'}
            cmd = "%s -f %s -p %s -q %s -d %s -m %s -o %s" % (intrvr_parser, self.pdb_id2path[iop.pdbid], pdb_complex[list(pdb_complex.keys())[0]], pdb_complex[list(pdb_complex.keys())[1]], self.idir, 'ABW', self.pdir)
            if self.verbose in [1,3]:
                print(cmd)
            os.system(cmd)
        for chain in iop.chain2tag.keys():
            iop.chain2record[chain] = self.extract_interface(iop, chain)
            iop.bound = True
        return iop


# It's more practical to gather Chain_record_for_interface_strings by MISA chain ID rather than by original file : we translate IOP into MIGP
    
    ## Rather than gathering the Chain_record_for_interface_string by complexe (with the IOP), we gather them by MISA_id with the MIGP
    def gather_by_MISA_ids(self):
        # First we recall all the different possible chain ids (A1, A2,..)
        self.all_MISA_ids = list(set([misa_chain_id for iop in self.all_iop for misa_chain_id in iop.chainid2chain.keys()]))
        #intervor_partner_MISA_ids = set([iop.chain2intervor_partner[key][1] for iop in self.all_iop for key in iop.chain2intervor_partner.keys()])
        #self.all_MISA_ids = list(intervor_partner_MISA_ids)
        for MISA_id in self.all_MISA_ids:
            print('MISA_id', MISA_id)
            if MISA_id in self.windows.keys(): # If the user has specified a special window for the display of the residues
                MIGP = MISA_id_group_processor(MISA_id, self.prefix, self.verbose, self.odir, self.windows[MISA_id])
            else:
                MIGP = MISA_id_group_processor(MISA_id, self.prefix, self.verbose, self.odir, None)
            for iop in self.all_iop:
                for chain in iop.chainid2chain[MISA_id]:
                    for record in [iop.chain2record[chain]]:
                        if record.MISA_id == MISA_id:
                            MIGP.all_records.append(record)
            self.all_MIGP[MISA_id] = MIGP
            print(self.all_MIGP)


# We extract consensus sequence for each MIGP that doesn't require a renumbering
    
    ## Create a dictonary containing the consensus aa at the interface for each MISA_id that has a coherent numbering of the residues(the consensus aa are defined in the paper)
    def create_dic_consensus(self):
        # We initialize the dic for each of the MIGP = each of the chain ids
        dic_occurence, dic_consensus = {}, {}
        for MISA_id in self.all_MISA_ids:
            if MISA_id not in self.to_renumber:
                dic_occurence[MISA_id] = defaultdict(list)

        # We fill dic_occurence
        for iop in self.all_iop:
            for record in iop.chain2record.values():
                if record.MISA_id not in self.to_renumber:
                    for i,res_id in enumerate(record.res_interface_index):
                        try:
                            dic_occurence[record.MISA_id][res_id].append(record.res_interface_seq[i])
                        except:
                            pdb.set_trace()
        # Then we fill dic_consensus from dic_occurence
        for MISA_id in self.all_MISA_ids:
            if MISA_id not in self.to_renumber:
                for res_id in dic_occurence[MISA_id].keys(): # We record only the most frequent aa
                    aminoacids = sorted(list(set(dic_occurence[MISA_id][res_id])))
                    self.all_MIGP[MISA_id].dic_consensus[res_id] = max(aminoacids, key=dic_occurence[MISA_id][res_id].count) # The most common aa at this position, converted in 1-letter code
    """                
    ## Record the consensus interface of the MISA id into a .txt file, located in args.odir
    def record_dic_consensus(self):
        for MISA_id in self.all_MISA_ids:
            file_dic_consensus = os.path.join(self.odir,'raw-data/%s-consensus_interface.txt' % MISA_id)
            with open(file_dic_consensus, 'wb') as dic_file:
                pickle.dump(self.all_MIGP[MISA_id].dic_consensus, dic_file)
    """
    
    ## For unbound files, we compare their sequence with the consensus sequence at interface if they are already correctly numbered, and add the newly created Chain_record_for_interface_string(s) to the appropriate MIGP(s)
    def create_unbound_MIGP(self, iop):
        for chain in iop.chain2tag.keys():
            #MISA_id = iop.chain2intervor_partner[chain][1]
            MISA_id  = iop.chain2chainid[chain]
            if MISA_id not in self.to_renumber:
                ref_index = list(self.all_MIGP[MISA_id].dic_consensus.keys()) # [417, ... ]
            else:
                ref_index = None # Will be computed later
            self.all_MIGP[MISA_id].all_records.append(self.create_record_from_res_index(iop, chain, ref_index))
            
   ## Harmonize for each MIGP the sequence of each of the Chain_record_for_interface_string it contains, and add the information about missing residues and the secondary structure
    def harmonize_records(self):
        if self.verbose in [1,3]:
            print('Harmonization of the Chain_records')
        for MIGP in self.all_MIGP.values():
            MIGP.get_extreme_indexes()
            MIGP.create_string_sequences()
            MIGP.record_interfaces(self.odir)

            
    def run(self):
        self.extract_interfacial_amino_acids()
        self.harmonize_records()
        return self.all_MIGP



