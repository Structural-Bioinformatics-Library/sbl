import os, sys
import re
import numpy as np
import pandas as pd
import math as math
from argparse import ArgumentParser
from collections import defaultdict
import itertools
import pdb
import shutil
import matplotlib.pyplot as plt
import matplotlib as mpl
from matplotlib.colors import ListedColormap
import base64
from io import BytesIO
import numbers

# xfc
#from Bio import PDB, AlignIO
import Bio
from Bio.PDB import Polypeptide, PDBParser, Selection
from Bio.PDB.DSSP import dssp_dict_from_pdb_file
from weasyprint import HTML, CSS
from weasyprint.fonts import FontConfiguration

from SBL import iRMSD as irmsd
from PALSE import *

#######################################################################################
# Known problematic cases :
# If a same chain is implied in several interfaces that you wish to study (for the bsa in particular)
# Could be handled by adding a field to Chain_record which specifies who is the partner


########################################################################################
#Parse the input data

##\sbl_add_package_main_class{Multiple_interface_string_alignment, SBL::Multiple_interface_string_alignment::MISA_input_specification_parser ,
##                            Parse the input file, containing all the chains to compare. If no option --no_intervor is specified, run sbl-intervor-ABW-atomic.exe, and if no option --no_vorlume run sbl-vorlume-pdb.exe. It also extracts the coloring information, either from the PDB file or from the vorlume output file (depending on the chosen coloring mode).
##                            Input parameters : - ifile (str : path to a .txt file) : each line is organized as follows : path/to/pdbfile (intervor_partnerid, chain, MISA_chain_id, tag) (...) (cf. User Manual for more details)
##                                               - idir (str : path to a directory)  : directory where to store intervor output files (or to look for them if they're already provided)
##                                               - run_intervor (bool) : if True, intervor is recomputed on each pair of chain of interest, according to ifile
##                                               - vdir (str : path to a directory) : directory where to store vorlume output files (or to look for them if they're already provided)
##                                               - run_vorlume (bool) : if True, vorlume is recomputed for each pdbfile.
##                                               - verbose (int) : int between 0 (no verbosity) and 3 (max verbosity).
##                                               - p (str) : str between 1 and 5 for the occupancy-policy
##                                               - coloring (str) : what is represented by the coloring : secondary structure, buried surface area, accessible surface area, delta of accessible surface area between bound and unbound, B factor...
##                                               - normalize_b_factor (int) : int between 0 (no normalization) and 2 (normalization with respect to all the residues from the chain)
##                       }
class MISA_input_specification_parser:
    
    ## \name Parse .txt ifile
    ## @{
    
    ## Default constructor
    def __init__(self, ifile, idir, run_intervor, vdir, run_vorlume, verbose, p, coloring, normalize_b_factor):
        self.ifile          = ifile
        self.idir           = idir # where to store/ look for intervor output files
        self.run_intervor   = run_intervor # bool
        self.vdir           = vdir # where to store/ look for vorlume output files
        self.run_vorlume    = run_vorlume # bool
        self.verbose        = verbose # int between 0 and 3 
        self.p              = p # occupancy policy, str between '1' and '5'
        self.coloring       = coloring # (str) : which coloring mode ('sse','bsa','asa','delta_asa','b_factor')
        self.coloring_value = {} # A dictionary to record the coloring value associated to each residue {pdbid : {chain_name : {resid:coloring value},...} ,...}
        self.normalize_b_factor = normalize_b_factor # (int) Normalization of the b-factor
        
    
    ## Parse the ifile and return four python dictionaries file_specs, pdb_complexes and pdb_id2path
    ## file_specs[('6yla', 'b')] = [('antibody', 'H', 'heavy', 'heavychain'), ('antibody', 'L', 'light', 'lightchain') ('spike', 'E', 'rbd', 'rbm')... ], with bound_status = 'b' (for 'bound') if there is more than one different intervor_partner (here 'spike' and 'antibody' on the corresponding line of ifile, and bound_status = 'u' otherwise.
    ## pdb_complexes['6yla'] = [{'antibody': 'HL', 'rbd' : 'E'},{'antibody': 'BC', 'rbd' : 'A'}...] (to handle cases when the same .pdb file contains several complexes)
    ## pdb_id2path['6lzg'] = '../data/pdb-data/6lzg.pdb'
    ## windows['rbd'] = (410, 523)
    def parse_txt(self):
        if self.verbose in [1,3]:
            print("Parsing ifile")
        file_specs = defaultdict(list) 
        pdb_complexes = defaultdict(list) 
        pdb_id2path = {}
        windows = defaultdict(list) 
        # Parse the .txt ifile as described if the header
        with open(self.ifile, 'r') as ifile:
            lines = ifile.readlines()
            try:
                assert len(lines) > 0   
            except:
                print('Problem in the reading of the ifile')
                sys.exit()
            for line in lines:
                re_window = re.compile("\[([\w, -._]+)\]") 
                rem = re_window.search(line)
                if rem:
                    if self.verbose in [1,3]:
                        print('window found ', rem.group(1))
                    window_spec     = rem.group(1) # 'MISA_chain_id (begin_idx_1, end_idx_1) (begin_idx_2, end_idx_2)...'
                    MISA_id_window = re.findall("^[\w\.\-\_\/]+", window_spec)[0] # MISA_chain_id associated to the window
                    list_subwindows = re.findall("\((\s*[\d]+[\s,-]+[\d]+\s*)\)", window_spec) # [ 'begin_idx_1, end_idx_1', 'begin_idx_2, end_idx_2', ...] 
                    re_subwindow    = re.compile("(\d+)[\s\-\,]+(\d+)")
                    for subwindows in list_subwindows: # 'begin_idx_1, end_idx_1'
                        (begin_idx, end_idx)    = (int(re_subwindow.search(subwindows).group(1)), int(re_subwindow.search(subwindows).group(2)))
                        windows[MISA_id_window].append((begin_idx, end_idx))
                else: # Either a window spec, or an intervor spec on a line
                    pdbfile_match = re.findall("^[\w\/\.\-]+", line) # Handle blank lines
                    if len(pdbfile_match) > 0:
                        if self.verbose in [1,3]:
                            print('file spec found in ',line)
                        pdbfile = pdbfile_match[0]
                        pdbid = pdbfile.split('/')[-1].split('.pdb')[0]
                        list_tuples = re.findall("\(\s*([\w\s,\-]+)\s*\)", line)
                        new_pdb_complex = defaultdict(list)
                        for i,tple_str in enumerate(list_tuples):
                            splitted_tuple = tple_str.split(', ') # [intervor_partner_id, chain_name, MISA_chain_id, tag]
                            new_pdb_complex[splitted_tuple[0]].append(splitted_tuple[1])
                        bound_status = 'u' # Default is unbound
                        if len(new_pdb_complex.keys()) >= 2: # bound
                            bound_status = 'b'
                        for i,tple_str in enumerate(list_tuples):
                            splitted_tuple = tple_str.split(', ') # [intervor_partner_id, chain_name, MISA_chain_id, tag]
                            file_specs[(pdbid,bound_status)].append(tuple(splitted_tuple))
                        pdb_id2path[pdbid] = pdbfile
                        for key,val in new_pdb_complex.items():
                            new_pdb_complex[key] = "".join(val)
                        if bound_status == 'b':
                            pdb_complexes[pdbid].append(new_pdb_complex)
        if self.verbose in [1,3]:
            print('Results of the parsing of the ifile')
            print('The windows found are :', windows)
            print('The file specifications found are :', file_specs)
            print('The correspondence between pdbid and path to the corresponding files are', pdb_id2path)
        return file_specs, pdb_complexes, pdb_id2path, windows

    ## @}
    ## \name Run Intervor and Vorlume
    ## @{

    ## Run sbl-intervor-ABW-atomic.exe on all bound files
    def run_intervor_calculation(self, file_specs, pdb_complexes, pdb_id2path):
        bound_files   = [pdbid for (pdbid,bound_status) in file_specs.keys() if bound_status == 'b']
        if self.verbose in [1,3]:
            print('files containing bound structures are', bound_files)
        for pdbid in bound_files:
            for pdb_complex in pdb_complexes[pdbid]:
                intervor_partners = list(pdb_complex.keys())
                self._run_intervor_calculation(pdb_id2path[pdbid], pdb_complex[intervor_partners[0]], pdb_complex[intervor_partners[1]])

    ## Call to sbl-intervor-ABW-atomic.exe
    def _run_intervor_calculation(self, pdbfile, chain_intervor_partner_A, chain_intervor_partner_B):
        exe = shutil.which('sbl-intervor-ABW-atomic.exe')
        try:
            assert exe != None
        except:
            print('sbl-intervor-ABW-atomic.exe not in PATH')
        cmd = "%s -f %s -P %s -P %s --output-prefix -p %s --directory %s --verbose %s" % (exe, pdbfile, chain_intervor_partner_A, chain_intervor_partner_B, self.p, self.idir, str(self.verbose))
        if self.coloring == 'bsa':
            cmd += " --bsa"
        if self.verbose in [1,3]:
            print(cmd)
        os.system(cmd)
    
    
    ## Run sbl-vorlume-pdb.exe on all files
    def run_vorlume_calculation(self, pdb_id2path):
        exe = shutil.which('sbl-vorlume-pdb.exe')
        try:
            assert exe != None
        except:
            print('sbl-intervor-ABW-atomic.exe not in PATH')
        for pdbfile in pdb_id2path.values():
            cmd = "%s -f %s --output-prefix -p %s --directory %s --verbose %s" %(exe, pdbfile, self.p, self.vdir, str(self.verbose))
            if self.verbose in [1,3]:
                print(cmd)
            os.system(cmd)
        
    ## @}
    ## \name Extract coloring value per residue
    ## @{

    ## Parse the filename from the output files produced by intervor, located in self.idir, and extract the buried surface area (bsa)
    def extract_bsa_from_xml(self):
        if self.verbose in [1, 3]:
            print('Extracting buried surface area (bsa) from the intervor files')
        self.coloring_value = defaultdict(dict) # {pdbid : {chain_name : {resid:bsa},...} ,...}
        # to parse : sbl-intervor-ABW-atomic__radius_water_1dot4__f_6m17__P_E__P_B___alpha_0__AB__buried_surface_area.xml
        re_filename = re.compile("__f_([\w]+)__P_([A-Z]+)__P_([A-Z]+)")
        for r, d, f in os.walk(self.idir):
            for ifn in f:
                if 'buried_surface_area.xml' in ifn:
                    rem = re_filename.search(ifn)
                    if rem:
                        pdbid, chains_intervor_partnerA, chains_intervor_partnerB = rem.group(1), list(rem.group(2)), list(rem.group(3))
                        try:
                            assert len(pdbid) > 0 and len(chains_intervor_partnerA) > 0 and len(chains_intervor_partnerB) > 0
                        except :
                            print("Problem for reading the intervor output file containing the buried surface area for %s")
                        all_chains = chains_intervor_partnerA + chains_intervor_partnerB
                        database = PALSE_xml_DB()
                        database.load_from_directory(self.idir, ifn)
                        # particles/atoms with a non-zero buried surface area
                        particles_bsa = database.get_all_elements_from_database("bsa_per_particle/item")[0]
                        for chain in all_chains :
                            self.coloring_value[pdbid][chain] = {}
                            # grab all resids with a non-zero bsa from the chain
                            filtered_by_chain = database.filter_elements_by_data_values_equal_to(particles_bsa, "chain_identifier", chain)
                            res_ids = database.get_all_data_values_from_elements(filtered_by_chain,"residue_sequence_number", int)
                            res_ids_list = sorted(list(set(PALSE_DS_manipulator.convert_listoflists_to_list(res_ids)))) 
                            total_bsa = 0
                            for res_id in res_ids_list:
                                # For each of these resids, get the bsa of each of its atoms, and sum them
                                res_id_atoms = database.filter_elements_by_data_values_equal_to(filtered_by_chain, "residue_sequence_number", str(res_id))
                                bsa_per_atom = PALSE_DS_manipulator.convert_listoflists_to_list(database.get_all_data_values_from_elements(res_id_atoms, "bsa", float))
                                bsa_resid = sum(bsa_per_atom)
                                self.coloring_value[pdbid][chain][res_id] = bsa_resid
                                total_bsa += bsa_resid
                            if self.verbose in [1, 3]:
                                print("Total buried surface area for chain %s from file %s is %s " %(chain, pdbid, str(complete_bsa)))
    
    ## If coloring = 'b_factor' : extract mean B-Factor per residue from PDB files, and convert it to isotropic B-factor in case of ANISOU (By taking the average of the eigenvalues). Eventually normalize it (if normalization_b_factor == 1). Otherwise, if coloring = 'sse', extract the secondary structure for each residue.
    def extract_coloring_from_pdb(self, pdb_id2path):
        if self.verbose in [1, 3]:
            print('extracting %' % self.coloring)
        self.coloring_value = defaultdict(dict) # {pdbid : {chain_name : {resid:coloring_value},...} ,...}
        p = PDBParser()
        for pdbid, pdbfile in pdb_id2path.items():
            dssp_dict = dssp_dict_from_pdb_file(pdbfile)[0] # dssp_dict[('A',(' ', 1, ' '))] = ('F', '-', 86, -121.2, 127.9, 1546, -2, -0.3, -84, -0.1, -119, -0.2, -2, -0.0)
            structure = p.get_structure('X', pdbfile)
            model = structure[0]
            for chain in model:
                chain_name = chain.get_id() # 'A'
                self.coloring_value[pdbid][chain_name] = {}
                all_b_factor_chain = [] # Record all the b_factor from a chain, to then standardize it (in term of mean and variance)
                for residue in chain.get_residues():
                    if self.coloring == 'b_factor':
                        b_factor_res = self.extract_b_factor_residue(pdbid, chain_name, residue)
                        if isinstance(b_factor_res, numbers.Number):
                            all_b_factor_chain.append(b_factor_res)
                    elif self.coloring == 'sse':
                        self.extract_secondary_structure_residue(dssp_dict, pdbid, chain_name,residue)
                if self.normalize_b_factor == 1 and self.coloring == 'b_factor' and len(all_b_factor_chain) > 0: # standardization
                    b_factor_mean, b_factor_std = np.mean(all_b_factor_chain), np.std(all_b_factor_chain)
                    for residue in chain.get_residues():
                        self.coloring_value[pdbid][chain_name][residue.get_id()[1]] = (self.coloring_value[pdbid][chain_name][residue.get_id()[1]] - b_factor_mean) / b_factor_std

 
    
    ## Extract the b_factor for one residue and record it in the dictionary containing the coloring values for each residue
    def extract_b_factor_residue(self, pdbid, chain_name, residue):
        res_b_factor = [] # b-factor of the atoms from the residue
        for atom in Selection.unfold_entities(residue, 'A'): # Extract all the atoms from the residue
            if atom.element != 'H': # We don't select the hydrogens, as they aren't here most of the time
                try: # In old pdb files, direct access to b_factor
                    res_b_factor.append(float(atom.get_bfactor()))
                except:
                    try : # In new pdb files, access to the ANISOU 
                        anisou = atom.get_anisou()
                        anisou = [float(anisou[i]) for i in anisou]
                        res_b_factor.append(sum(anisou[:3])/3) # Arithmetic mean of the diagonal values
                    except:
                        if self.verbose in [1, 3]:
                            print('Error in the extraction of the b_factor of %s - chain %s - residue %s' %(pdbid, chain_name, residue.get_id()[1])) 
        if len(res_b_factor) == 0: # No B factor for any of the atoms of the residue
            self.coloring_value[pdbid][chain_name][residue.get_id()[1]] = 'N'
        else:
            if self.verbose in [1, 3]:
                print('No B factor for residue %s from chain %s from pdb file %s' %(residue.get_id()[1], chain_name, pdbid))
            self.coloring_value[pdbid][chain_name][residue.get_id()[1]] = sum(res_b_factor)/len(res_b_factor)
        return self.coloring_value[pdbid][chain_name][residue.get_id()[1]]  
    
    
    ## Extract the secondary structure for each residue from the PDB file, in the DSSP convention and record it in the dictionary containing the coloring values for each residue
    def extract_secondary_structure_residue(self, dssp_dict, pdbid, chain_name, residue):
        try : # If the residue is present 
            self.coloring_value[pdbid][chain_name][residue.get_id()[1]] = dssp_dict[(chain_name, (' ',residue.get_id()[1],' '))][1] if dssp_dict[(chain_name, (' ',residue.get_id()[1],' '))][1] != '-' else 'O' # In case of '-' character for Other, we replace it by 'O'
        except: # If the residue is missing
            self.coloring_value[pdbid][chain_name][residue.get_id()[1]] = 'N' # residue.get_id() = (' ',resid,' ')        

        
    ## Parse the filename from the output files produced by sbl-vorlume, located in self.vdir, to extract the accessible surface area (asa)
    def extract_asa_from_xml(self):
        if self.verbose in [1, 3]:
            print('Extracting accessible surface area (asa) from the xml files')
        self.coloring_value = defaultdict(dict) # {pdbid : {chain_name : {resid:asa},...} ,...}
        # to parse : sbl-vorlume-pdb__radius_water_1dot4__f_6crw__alpha_0__sample_eps_1__residues_volume.xml
        re_filename = re.compile("__f_([\w]+)__alpha")
        for r, d, f in os.walk(self.vdir):
            for ifn in f:
                if 'residues_volume.xml' in ifn:
                    rem = re_filename.search(ifn)
                    if rem:
                        pdbid = rem.group(1)
                        try:
                            assert len(pdbid) > 0 
                        except :
                            print("Problem for reading the intervor output file containing the buried surface area for %s")
                        database = PALSE_xml_DB()
                        database.load_from_directory(self.vdir, ifn)
                        # particles/atoms with a non-zero buried surface area
                        particles_asa = database.get_all_elements_from_database("residues/item")[0]
                        chains = database.get_all_data_values_from_elements(particles_asa,"chain_identifier", str)
                        chains = list(set(PALSE_DS_manipulator.convert_listoflists_to_list(chains)))
                        for chain in chains :
                            self.coloring_value[pdbid][chain] = {}
                            # grab all resids with a non-zero asa from the chain
                            filtered_by_chain = database.filter_elements_by_data_values_equal_to(particles_asa, "chain_identifier", chain)
                            res_ids = database.get_all_data_values_from_elements(filtered_by_chain,"residue_sequence_number", int)
                            res_ids_list = sorted(list(set(PALSE_DS_manipulator.convert_listoflists_to_list(res_ids)))) 
                            for res_id in res_ids_list:
                                # For each of these resids, get its asa
                                res_id_element = database.filter_elements_by_data_values_equal_to(filtered_by_chain, "residue_sequence_number", str(res_id))
                                asa_res_id = PALSE_DS_manipulator.convert_listoflists_to_list(database.get_all_data_values_from_elements(res_id_element, "area", float))[0]
                                self.coloring_value[pdbid][chain][res_id] = asa_res_id
                        if self.verbose in [1, 3]:
                            print("Accessible surface area for chain %s from file %s is %s " %(chain, pdbid, self.coloring_value[pdbid][chain]))
                            
        
    ## @}
    ## \name Run the parsing from all the input data
    ## @{

    ## Parse ifile, parse intervor output data if --no_intervor, otherwise intervor ouput data are (re)computed)
    def run(self):
        file_specs, pdb_complexes, pdb_id2path, windows = self.parse_txt()
        if self.run_intervor:
            if self.verbose in [1,3]:
                print('running intervor')
            self.run_intervor_calculation(file_specs, pdb_complexes, pdb_id2path)
        if self.coloring == 'bsa':
            self.extract_bsa_from_xml()
        elif self.coloring in ['asa', 'delta_asa']:
            if self.run_vorlume:
                self.run_vorlume_calculation(pdb_id2path)
            self.extract_asa_from_xml()
        elif self.coloring in ['sse','b_factor']:
            self.extract_coloring_from_pdb(pdb_id2path)
        return file_specs, pdb_complexes, pdb_id2path, windows, self.coloring_value
    
    ## @}
#######################################################################################
##\sbl_add_package_main_class{Multiple_interface_string_alignment, SBL::Multiple_interface_string_alignment::Coloring_tools;
##                            Some methods to handle the coloring of the i-strings
##                            Input parameters : 
##                                  - coloring : (str) 'sse' for secondary structure, 'bsa' for buried surface area, 'asa' for accessible surface area or 'delta_asa' for difference between asa and mean-asa
##                                  - min_col_val and max_col_val (float) : the extreme values for the surface area
##                      }
class Coloring_tools:
    
    ## \name Init method
    ## @{
    def __init__ (self, coloring, min_col_val, max_col_val, min_delta_asa, max_delta_asa):
        try:
            assert coloring in ['sse', 'bsa', 'asa', 'delta_asa', 'b_factor']
        except:
            print('Error for the coloring : %s is not part of the recognized colorings : sse, bsa, asa, delta_asa, b_factor' % coloring)
        self.coloring       = coloring # (str) example : 'bsa'
        self.min_col_val    = min_col_val # (float) example : -45.7
        self.max_col_val    = max_col_val # (float) example : 150.9
        self.min_delta_asa  = min_delta_asa # (float)
        self.max_delta_asa  = max_delta_asa # (float)
        self.dic_legend_sse = {'H' : '4-turn helix', 'B' : 'Isolated beta-bridge residue', 'E' : 'Extended strand', 'G' : '3-turn helix', 'I' : '5-turn helix', 'T' : 'Hydrogen bonded turn', 'S' : 'Bend', 'O' : 'Other', 'N' : 'Missing Residue'}
        self.dic_correspondence_sse = {'G' : '#E88E04', 'H' : '#E84904', 'I' : '#E80704', 'B' : '#0476E8', 'E' : '#0E04E8', 'S' : '#8CD102','T' : '#029335',  'O' : '#633604',  'N' : '#636563'}
        self.legend_default_colorbar = {'bsa':'Buried Surface Area (in A)', 'asa':'Accessible Surface Area (in A)', 'delta_asa':'Unbound structures : per residue i, ASA[i] (in A) ','b_factor':'B Factor (in A^2)'}
    ## @}

    
    ## \name Create the legend for the coloring of the i-string in the output files
    ## @{
    def create_coloring_legend(self, header):
        coloring_legend = []
        # If the coloring corresponds to the secondary structure
        if self.coloring == 'sse':
            coloring_legend.append('\n<i>Color scheme for secondary structures :</i>')
            n_items_by_row = 5 # Number of legend items by row
            for i,(key,val) in enumerate(self.dic_correspondence_sse.items()):
                header.append('#%s { \ncolor: %s;\n font-family: DejaVu Sans Mono; \n;font-size: 10px\n; line-height: small\n   } \n' % (key,val))
                if i % n_items_by_row == 0:
                    coloring_legend.append('\n')
                coloring_legend.append('<span id="%s">%s</span>  -  ' % (key,self.dic_legend_sse[key]))
        
        # If the coloring corresponds to a continuous quantity, such as a surface area or the b factor
        else :
            coloring_legend.append('<i>Color scheme for the residues :</i> \n')
            coloring_legend.append('<span style="color: %s; -webkit-print-color-adjust: exact;">%s</span> ' % (mpl.colors.to_hex('dimgrey'), '\nIn dark grey, residues with missing data for coloring\n\n'))
            if self.coloring == 'delta_asa': # Special colormap for delta_asa
                cmap_neg = mpl.cm.winter # cmap for negative values in delta_asa
                cmap_pos = mpl.cm.spring # cmap for positive values in delta_asa
                darkness_parameter = 1.0 
                img, self.cmap_delta_asa = self.add_colorbar_to_legend(cmap_neg, darkness_parameter, self.min_delta_asa, self.max_delta_asa, cmap_pos)
                coloring_legend.append("Bound structures : per residue i, delta_ASA = ASA[i] - mean(ASA[i]) (computed using the unbound structures) (in A)\n %s \n" % img)
                coloring_legend.append('\n   <span style="color: %s; -webkit-print-color-adjust: exact;">%s</span>' % (mpl.colors.to_hex('darkgrey'), '  In light grey residues in bound structure for which miss corresponding ASA values in the unbound structures\n')) 
            self.cmap = mpl.cm.autumn.reversed() # Default cmap to be used for coloring
            darkness_parameter = 0.8 # Between 0.0 and 1.0, slightly darker to be more readable
            img, self.cmap = self.add_colorbar_to_legend(self.cmap, darkness_parameter, self.min_col_val, self.max_col_val)
            coloring_legend.append("%s \n %s \n" % (self.legend_default_colorbar[self.coloring], img))      
        coloring_legend.append('\n\n')
        return "".join(coloring_legend), header
        
    ## Convert a matplotlib colorbar into an HTML fig
    def add_colorbar_to_legend(self, cmap, darkness_parameter, min_val, max_val, cmap2=None):
        fig, ax = plt.subplots(figsize=(3, 0.5))
        fig.subplots_adjust(bottom=0.5)
        if cmap2: # If 2 cmap are provided, we fusion them proportionnaly to min_val and max_val
            # We compute the proportionnal length (= nb of colors, with a total number of colors = 100000 colors) from the two colorbars : the first one goes from min_val to 0, and the second from 0 to max_val
            proportion_length_1 = int(((0 - min_val) / (max_val - min_val))*100000)
            proportion_length_2 = 100000 - proportion_length_1
            colors1 = cmap( np.linspace(0., 1, proportion_length_1))
            colors2 = cmap2(np.linspace(0., 1, proportion_length_2))
            colors  = np.vstack((colors1, colors2))
            cmap    = mpl.colors.LinearSegmentedColormap.from_list('colormap', colors)
            
        # Return an HTML fig corresponding to the colorbar
        norm = mpl.colors.Normalize(vmin=min_val, vmax=max_val)
        cmap = cmap(np.arange(cmap.N))
        cmap[:,0:3] *= darkness_parameter 
        cmap = ListedColormap(cmap)
        
        cb1 = mpl.colorbar.ColorbarBase(ax, cmap=cmap,norm=norm,orientation='horizontal')
        # Record it as a temporary figure, to convert it to html
        tmpfile = BytesIO()
        fig.savefig(tmpfile, format='png')
        encoded = base64.b64encode(tmpfile.getvalue()).decode('utf-8')
        return '<img src=\'data:image/png;base64,{}\'>'.format(encoded), cmap
    
    ## @}
    ## \name Return the color of one letter in hex format
    ## @{
    
    ## Return the hexadecimal color of a letter according to it's coloring value
    def color_letter(self, bound, color_value):
        # bound is a boolean indicating if the chain_record is bound
        
        # If we're interested in the secondary structure
        if self.coloring == 'sse':
            return self.dic_correspondence_sse[color_value]
        
        # Else if we're interested in a continuous coloring value, such as surface area or b_factor
        elif color_value == 'N': # If the coloring value is unknown, we display it in dimgrey
            color = mpl.colors.to_hex('dimgrey')
        elif color_value == 'B': # In the delta_asa coloring mode, if we had no reference value for the accessible surface area of the residue, we display it in darkgrey
            color = mpl.colors.to_hex('darkgrey')
        elif self.coloring in ['bsa', 'asa', 'b_factor'] or not bound: # If we're interested in buried surface area, accessible surface area (asa), or for the delta_asa coloring, we display the unbound structure in the asa mode
            if self.max_col_val > self.min_col_val:
                color = mpl.colors.to_hex(self.cmap((color_value - self.min_col_val) / (self.max_col_val - self.min_col_val)))
            else:
                color = mpl.colors.to_hex(self.cmap(self.min_col_val))
        else : # self.coloring == delta_asa
            if self.max_delta_asa > self.min_delta_asa:
                color = mpl.colors.to_hex(self.cmap_delta_asa((color_value - self.min_delta_asa) / (self.max_delta_asa - self.min_delta_asa)))
            else:
                color = mpl.colors.to_hex(self.cmap_delta_asa(0))
        return color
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
    def __init__(self, pdbid, pdbfile, chain, MISA_chain_id, tag, res_interface_index, res_interface_seq, bound, verbose):
        self.pdbid = pdbid # 6lzg
        self.bound = bound # Default is False
        self.pdbfile = pdbfile # ../data/pdb-data/6lzg.pdb
        self.chain = chain # A,B or C for 6vyb.pdb
        self.name = "%s-%s-%s" %(tag, pdbid, chain)
        self.MISA_chain_id = MISA_chain_id # 'rbd' for example
        self.sequence = "" # "-------K----L..."
        self.tag = tag # 'bound'
        self.resolution = 0.0 # in Angstrom : initialized later
        (self.min_id, self.max_id) = (min(res_interface_index), max(res_interface_index)) if len(res_interface_index)>0 else (1,1) # 333, 520
        self.res_interface_index = res_interface_index # [417, 425...]
        self.res_interface_seq = res_interface_seq # [A, L,..]
        self.missing_res, self.present_res_names = [], {} # [112, 118,...],  {'111':'S',...}
        self.coloring_value = {} # coloring_value[resid] = character or float according to the coloring scheme chosen
        self.diff_interface_res, self.diff_interface_resnames = set([]), set([]) # If self.bound : record the residues that are not at the interface in this file, but that are part of the interface in other files. They'll be displayed in italic.
        self.verbose = verbose
    
    ## @}
    ## \name Create the string representation of the sequence at the interface, including the secondary structure
    ## @{
    
    ## Extend the sequence with "-", from the min of the min_id up to the max of the max_id of the MISA_chainid_group_processor, so all sequences from the same Group_Chain_id have the same length
    def complete_sequence(self, global_min_id, global_max_id): # So all the sequences have the same length
        to_append_before, to_append_after = self.min_id - global_min_id, global_max_id - self.max_id
        self.sequence = to_append_before * "-" + self.sequence + to_append_after * "-"

    ## Extract the present and the missing residues (in the range of interest) from the .pdb file
    def get_present_and_missing_res(self):
        if self.verbose in [1,3]:
            print('get_present_and_missing_res for %s' % self.name)
        p = PDBParser(QUIET=True)
        structure = p.get_structure('structure', self.pdbfile)
        present_res_names, missing_res = {}, []
        for residue in Selection.unfold_entities(structure[0][self.chain], 'R'):
            if residue.id[0] == ' ' and residue.id[1] >= self.min_id and residue.id[1] <= self.max_id: # res.id[0] == ' ' <=> not an heteroresidue
                present_res_names[residue.id[1]] = Polypeptide.index_to_one(Polypeptide.three_to_index(residue.get_resname())) # present_res_names[111] = A

        for residue in structure.header['missing_residues']:
            if residue['chain'] == self.chain and residue['ssseq'] >= self.min_id and residue['ssseq'] <= self.max_id: # If the residue is part of the right chain, and is part of the portion of sequence of interest
                if residue['insertion'] == None: # If it wasn't replaced, it's a missing residue
                    missing_res.append(residue['ssseq'])
                else: # Else it's part of the present residues
                    present_res_names[residue['ssseq']] = Polypeptide.index_to_one(Polypeptide.three_to_index(residue.get_resname()))
                    
        # The explicit information for the missing residues doesn't include the residues outside the pdbfile_min_res and the pdbfile_max_res from the .pdb file. 
        # Thus, we append to the missing res all the residues between pdbfile_min_res and self.min_id, and the residues between pdbfile_max_res and self.max_id
        try :
            pdbfile_min_res, pdbfile_max_res = min(list(present_res_names.keys())), max(list(present_res_names.keys()))
            missing_res += [i for i in range(self.min_id, pdbfile_min_res) if self.min_id < pdbfile_min_res] + [i for i in range(pdbfile_max_res + 1, self.max_id) if pdbfile_max_res < self.max_id]
        except: # No present residue
            print('Error for %s' % str(self.name), 'it will create error in the following calculations, please remove it from the ifile')
        self.present_res_names, self.missing_res = present_res_names, missing_res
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
            assert len(set(self.missing_res).intersection(set(list(self.present_res_names.keys())))) == 0
        except:
            print('some residues are both in the missing residues and in the present residues :', set(self.missing_res).intersection(set(list(self.present_res_names.keys()))))
        missing_res_interface = set(list(dic_consensus.keys())).intersection(set(self.missing_res))
        present_res_in_ref_interface = set(list(dic_consensus.keys())).intersection(set(list(self.present_res_names.keys())))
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
        self.sequence = "".join(sequence_as_list)

    
    ## Extract and store the coloring value for each residue. The residue without coloring information receive the 'N' tag, for None. Returns the extreme (numerical) values for the coloring information.
    def add_coloring_to_record(self, global_coloring, normalize_b_factor):
        # global_coloring = {pdbid : {chain_name : {resid:coloring_value},...} ,...}
        if self.verbose in [1,3]:
            print('extract coloring for %s' % self.name)
        min_col_val, max_col_val = 0.0, 0.0 # The extreme values among the coloring values of the Chain_record
        for resid in self.present_res_names.keys():
            total_b_factor = [] # A list to record all the b factors
            try: # If the residue has a coloring value
                self.coloring_value[resid] = global_coloring[self.pdbid][self.chain][resid]
                # If the coloring value is numerical (for example not the sse coloring)
                if isinstance(self.coloring_value[resid], numbers.Number):
                    if self.coloring_value[resid] > max_col_val:
                        max_col_val = self.coloring_value[resid]
                    if self.coloring_value[resid] < min_col_val:
                        min_col_val = self.coloring_value[resid]
            except: # If there is a missing coloring value
                self.coloring_value[resid] = 'N' # For None
        for resid in self.missing_res:
            self.coloring_value[resid] = 'N'
        if normalize_b_factor == 2:
            min_col_val, max_col_val = self.normalize_b_factor_according_to_displayed_residues(min_col_val, max_col_val)
        return min_col_val, max_col_val
    
    ## Normalize b_factor according to the displayed residues (if normalize_b_factor == 2) and update the extreme numerical values for the b_factor coloring value
    def normalize_b_factor_according_to_displayed_residues(self, min_col_val, max_col_val):
        min_col_val, max_col_val = 0.0, 0.0 # The extreme values among the coloring values of the Chain_record
        if self.verbose in [1, 3]:
            print('Normalizing B-factor with respect to the displayed residues')
        all_b_factor = [self.coloring_value[resid] for resid in self.present_res_names.keys() if isinstance(self.coloring_value[resid], numbers.Number)]
        if len(all_b_factor) > 1:
            b_factor_mean, b_factor_std = np.mean(all_b_factor), np.std(all_b_factor)
            for resid in self.present_res_names.keys():
                if isinstance(self.coloring_value[resid], numbers.Number):
                    if b_factor_std > 0:
                        self.coloring_value[resid] = ( self.coloring_value[resid] - b_factor_mean ) / b_factor_std
                        if self.coloring_value[resid] > max_col_val:
                            max_col_val = self.coloring_value[resid]
                        if self.coloring_value[resid] < min_col_val:
                            min_col_val = self.coloring_value[resid]
        return min_col_val, max_col_val

    ## @}
    ## \name Conversion to html
    ## @{
    
    ## Translate the i-string in an html string
    def translated_sequence(self, begin_idx, end_idx, color_tool):
        if self.verbose in [1,3]:
            print('translate sequence from %s to html string' % self.name)
        # Translate a portion of the sequence (defined by begin_idx and end_idx) to CSS format, with the appropriate color code.
        #color_correspondence = {'H' : '#FF0000', 'B' : '#00B5FF', 'E' : '#0500FF', 'G' : '#FF6E00', 'I' : '#B30000', 'T' : '#CF8C01', 'S' : '#07C700', 'N' : '#000000', 'M' : '#636563'}
        new_sequence = []
        for idx in range(begin_idx, end_idx):
            color = color_tool.color_letter(self.bound, self.coloring_value[idx])
            if idx in self.diff_interface_res : 
                new_sequence.append('<i><span style="color: %s; -webkit-print-color-adjust: exact;">%s</span></i>' % (color,self.sequence[idx - self.min_id]))
            else:
                new_sequence.append('<span style="color: %s; -webkit-print-color-adjust: exact;">%s</span>' % (color,self.sequence[idx - self.min_id]))
        new_sequence.append('\n')
        return "".join(new_sequence)

    ## Test a partial equality between two Chain_record_for_interface_string, in order to test if their display is the same
    def is_equal(self, record2):
        # A partial equality, necessary and sufficient for the output of both records to have an identical display
        if (self.MISA_chain_id == record2.MISA_chain_id) and (self.bound == record2.bound) and (set(self.missing_res) == set(record2.missing_res)) and (self.diff_interface_res == record2.diff_interface_res) and (self.diff_interface_resnames == record2.diff_interface_resnames) and (self.res_interface_seq == record2.res_interface_seq) and (self.res_interface_index == record2.res_interface_index) and (self.coloring_value == record2.coloring_value) and (self.coloring_value == record2.coloring_value):
            if self.verbose in [1,3]:
                print('%s and %s have the same display' %(self.name, record2.name))
            return True
        if self.verbose in [1,3]:
            print('%s and %s have the different displays because :' %(self.name, record2.name))
            if self.MISA_chain_id != record2.MISA_chain_id:
                print('%s MISA_chain_id = %s while %s MISA_chain_id = %s' %(self.name, self.MISA_chain_id, record2.name, record2.MISA_chain_id))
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
                print('%s secondary_structure :' %self.name, self.coloring_value, 'while %s secondary structure :' %record2.name, record2.coloring_value)
            if self.coloring_value != record2.coloring_value:
                print('%s surface_area :' %self.name, self.coloring_value, 'while %s surface_area:'  %record2.name, record2.coloring_value)
        return False
    ## @}

########################################################################################

##\sbl_add_package_main_class{Multiple_interface_string_alignment, SBL::Multiple_interface_string_alignment::Intervor_output_parser ,
##                            An intermediary class to record the output(s) of intervor on a file (so possibly on several complexes)
##                            Input parameters:
##                              - pdbid (str) (example : '6lzg')
##                              - list_specs (list of four-tuples) : [('A', 'H', 'heavy', 'heavychain'), ('A', 'L', 'light', 'lightchain') ('B', 'E', 'rbd', 'rbm')... ]
##                       }

# Intervor_output_parser will be denoted as IOP
class Intervor_output_parser:
    
    ## \name Init method
    ## @{
    def __init__(self, pdbid, list_specs):
        self.bound = False # A flag to record if the structure is bound : default = No
        self.pdbid = pdbid # '6yla'
        self.pdb_complexes = [] # [{A: 'HL', 'B' : 'E'}, {A: 'BC', 'B' : 'A'}] (6yla.pdb contains two homologous complexes)
        self.intervor_partner2chain = defaultdict(list) # intervor_partner2chain['A'] = ['H','L']
        self.chainid2chain = defaultdict(list) # chainid2chain['heavy'] = ['H','B']
        self.chain2intervor_partner = {} # chain2intervor_partner['H'] = (A, heavy)
        self.chain2tag = {} # chain2tag['H'] = 'heavychain'
        self.chain2record = {} # chain2record['H'] = Chain_record_for_interface_string(...)
        for spec in list_specs: # spec = (intervor_partner_id, chain_name, MISA_chain_id, tag)
            self.intervor_partner2chain[spec[0]].append(spec[1])
            self.chainid2chain[spec[2]].append(spec[1])
            self.chain2tag[spec[1]] = spec[3]
            self.chain2intervor_partner[spec[1]] = (spec[0], spec[2])
    ## @}
    
########################################################################################


##\sbl_add_package_main_class{Multiple_interface_string_alignment, SBL::Multiple_interface_string_alignment::MISA_chainid_group_processor ,
##                            Groups all chains sharing the same MISA chainid (= homologous chains) -- see paper, and process them as a batch.
##                            Input parameters:
##                              - MISA_chain_id (str) the MISA_chain_identifier, used (cf. the paper). Example 'rbd'
##                              - prefix (str) Prefix for the output filenames 
##                              - verbose (int) verbosity, between 0 and 3
##                              - window (2-tuple of int) : the range of aa to which the display of the aa from the chains of the MISA_chainid_group_processor index is restricted. Example (410, 503)
##                          }    

# MISA_chainid_group_processor will be denoted as MCGP 
class MISA_chainid_group_processor:
    
    ## \name Initialization of the different fields
    ## @{
    
    def __init__(self, MISA_chain_id, prefix, verbose, window=None):
        self.MISA_chain_id = MISA_chain_id # 'rbd'
        self.prefix = prefix # Prefix for the output filenames
        self.verbose = verbose # Verbosity (int) between 0 and 3
        self.window = window # [] or [(min_idx, max_idx), ...]
        self.extreme_indexes = (0,0) # min_id and max_id among all the Chain_record_for_interface_strings from all_records
        self.all_records = [] # [Chain_record_for_interface_string(...), Chain_record_for_interface_string(...),..]
        self.dic_consensus = {} # _{417 : ARG, 420 : LYS,...} <=> at position 417, ARG is the most frequent residue, at position 420 it's LYS ...
        self.equal_records = defaultdict(list) # {'record_name_A':['record_name_B',...]} <=> these records have the same output
        self.coloring = "" # (str) 'sse', 'bsa', 'asa' or 'delta_asa'. updated later
        self.min_col_val, self.max_col_val = 0.0, 0.0 # The default values for the minimal and maximal surface area per residue. They're updated later.
        self.mean_sa = {} # {resid:mean_asa} A dictionary recording the mean value for the accessible surface area for each residue in the unbound structures.
        

    ## Compute the extreme indexes, which are the minimum from the min_val of each chain, and the maximum of the max_dix of each chain
    def get_extreme_indexes(self):
        mins_id, maxs_id = [], [] # To record min_id and max_id from each record
        if self.window != None:
            if self.verbose in [1,3]:
                print('window found for %s' % self.MISA_chain_id, self.window)
            all_min_indexes, all_max_indexes = list(zip(*self.window)) # Zip allow to gather all the min (resp. max) indexes from self.window in a single tuple
            self.extreme_indexes = (min(all_min_indexes), max(all_max_indexes))
        else:
            if self.verbose in [1,3]:
                print('no window found for %s' % self.MISA_chain_id, self.window)
            for record in self.all_records:
                if len(record.res_interface_index) > 0: # Filter some degenerate cases where the whole interface is missing
                    mins_id.append(record.min_id)
                    maxs_id.append(record.max_id)
            self.extreme_indexes = (min(mins_id), max(maxs_id))
            self.window = [self.extreme_indexes] # If no restriction on the display of the residue, we print from the min index up to the max index
            
        
    ## Create a string representation for the sequence of each chain of the MCGP
    def create_string_sequences(self):
        for record in self.all_records:
            record.create_string_sequence(self.dic_consensus, self.extreme_indexes[0], self.extreme_indexes[1])


    ## Identify Chain_record_for_interface_string with identical display, and record them in self.equal_records as follow : {representant_record.name : [names, from, all, identical, records]}
    def gather_equal_records(self):
        # We wish to identify identical records, and record them as follow in equal_records: {representant_record.name : [names, from, all, identical, records]}
        all_pair_names = []
        for pair in itertools.combinations(self.all_records,2):
            # As self.all_records is ordered, and as itertools.combinations preserves the order
            # we don't need to construct an union-find structure, but just to take as representant_record the record pair[0]
            if pair[0].is_equal(pair[1]):
                self.equal_records[pair[0].name].append(pair[1].name)


    ## Gather the necessary information for the coloring of each Chain_record_for_interface_string
    def extract_coloring_information(self, coloring, global_coloring, normalize_b_factor, global_max_col_val=None):
        self.coloring = coloring
        for record in self.all_records:
            min_col_val, max_col_val = record.add_coloring_to_record(global_coloring, normalize_b_factor) # Or add the surface area data
            # For the display, we need to know the highest value of surface area per residue. (The lowest is 0).
            if max_col_val > self.max_col_val:
                self.max_col_val = max_col_val 
            if min_col_val < self.min_col_val:
                self.min_col_val = min_col_val
                
        """        
        if global_max_col_val: # If the user has provided a global_max_col_val
            if coloring in ['bsa', 'asa', 'delta_asa', 'b_factor']:
                if self.max_col_val < global_max_col_val:
                    self.max_col_val = global_max_col_val
                else:
                    print('The provided value for the maximal surface area %s is lower than the maximum value encountered %s. The global maximal value will be used instead of the provided one' % (str(global_max_col_val), str(self.max_col_val)))
        """
        min_delta_asa, max_delta_asa = 0.0, 0.0 # Extreme values for delta_asa : will only be used if coloring == delta_asa
        if self.coloring == 'delta_asa':
            valid_mean = self.compute_mean_asa() # valid_mean is a bool that record if a mean accessible surface area has been computed
            if valid_mean:
                min_delta_asa, max_delta_asa = self.compute_delta_asa()
            else: # If the computing of the mean accessible surface area was impossible, we use ASA instead of DELTA ASA
                self.coloring = 'asa'

        # Initialization of the coloring tool for the MISA chain group processor
        self.color_tool = Coloring_tools(self.coloring, self.min_col_val, self.max_col_val, min_delta_asa, max_delta_asa)                


    ## Compute the mean accessible surface area among the different unbound structures, if they do exist, and returns a boolenan indicating if the computation succeeded
    def compute_mean_asa(self):
        dic_all_asa = defaultdict(list) # {resid:[asa1,...]}
        dic_mean_asa = {}
        for record in self.all_records:
            if not record.bound: # If the structure is unbound
                for resid, asa in record.coloring_value.items():
                    if asa != 'N': # If asa different from None
                        dic_all_asa[resid].append(asa)
        if len(list(dic_all_asa.keys())) < 1:
                self.coloring == 'asa'
                print('You asked for a coloring delta_asa for %s, but you did not provide unbound files, necessary to compute the difference between the accessible surface area in bound structures vs. in unbound structures. The coloring will thus be asa' % self.MISA_chain_id)
                return False
        for resid in dic_all_asa.keys():
            dic_mean_asa[resid] = sum(dic_all_asa[resid])/len(dic_all_asa[resid])
        self.mean_asa = dic_mean_asa
        return True
        
    ## Compute the difference between the mean accessible surface area for each resid of each record and the actual value
    def compute_delta_asa(self):
        # Record the extreme values for delta_asa
        min_delta_asa, max_delta_asa = 0.0, 0.0 
        for record in self.all_records:
            if record.bound: # We compute delta_asa only for the bound structures
                for resid, asa in record.coloring_value.items():
                    if asa != 'N': # If asa different from None
                        try: # if self.mean_asa[resid] exists
                            record.coloring_value[resid] = asa - self.mean_asa[resid]
                            
                            if record.coloring_value[resid] < min_delta_asa:
                                min_delta_asa = record.coloring_value[resid]
                            elif record.coloring_value[resid] > max_delta_asa:
                                max_delta_asa = record.coloring_value[resid]
                        except: # The residue didn't exist among the unbound structures <=> self.mean_asa[resid] did not exist
                            record.coloring_value[resid] = 'B'
                        

        return min_delta_asa, max_delta_asa

            
## @}
## \name Create output files
## @{

    ## Create the header of the html, containing the legend and the color encoding
    def header_html(self, bool_legend):
        # legend : (bool) if True, display the legend
        if self.verbose in [1,3]:
            print('create header html for %s' %self.MISA_chain_id)
        # Create the header from the HTML file
        header = ['<!DOCTYPE html>\n<html lang = "en-US"> \n <head>\n <meta charset = "UTF-8">\n <style> \n']
        header.append('#resid {\n font-family: DejaVu Sans Mono;\n font-size: 10px\n; line-height: small\n}')
        header.append('<div style="width: 100px;  padding-top:10px; padding-bottom:10px;border: 1px solid #A0A0A0; text-align: center;background: #C0C0C0;">%s</div>' % self.MISA_chain_id)
        legend = []
        coloring_legend, header = self.color_tool.create_coloring_legend(header)
        if bool_legend:
            legend.append('<i>Legend for the amino acids (aa) encoding :</i>\n \n For aa not at the interface :\n   <b>_</b>  if aa is missing\n   <b>-</b> if aa is present\n \n For aa at the interface :\n   <b>*</b>  if aa is missing\n   <b>X</b> if consensus aa (= most frequent among the bound structures, and in case of tie the first by alphabetical order)\n   <b>x</b>  otherwise \n   <i>(For bound structure files only) : </i>\n   <b><i>x</i></b> or <b><i>X</i></b>  if the aa is part of the consensus interface but not part of the interface of this file \n \n')     
            legend.append(coloring_legend)
        header.append(' </style>\n </head>\n <body>\n <pre contenteditable="true" style="font-size: 11px; ">\n')
        header.append("".join(legend))
        ender  = '\n</pre>\n </body>\n</html>'
        return "".join(header), ender

    ## Adjust the spacing for the different Chain_record_for_interface_string.name , and call the different funtions necessary to create the output files 
    def create_output_files(self, odir, legend):
        self.gather_equal_records()
        # First compute some formating parameters (like spacing and record names)
        default_spacing = 15
        names = ["%s with res :%s" %(record.name, str(record.resolution)) for record in self.all_records] + ['Residue Index']
        # Compute the spacing between chain name and sequence, in order to align all the sequences
        max_len_name = max([len(name) for name in names])
        dic_between_space = {}
        for name in names:
            len_spacing = default_spacing + max_len_name - len(name)
            dic_between_space[name] = "".join([" " for i in range(len_spacing)])
        # Length of each alignment is arbitrarily set to 60 aa per row
        len_align = 60

        # Then create the new pdf and html files
        self.generate_html_pdf(dic_between_space, len_align, odir, legend)

    
    ## Round up an integer to the nearest upper ten
    @staticmethod
    def roundupperten(x): 
        return x if x % 10 == 0 else x + 10 - x % 10


    ## Display a block of i-string alignment from a beginning index (begin_idx) up to an end index (end_idx)
    def create_block_sequences(self, dic_between_space, begin_idx, end_idx, display_names=True):
        if self.verbose in [1,3]:
            print('Create one block of sequences for %s between %s and %s' %(self.MISA_chain_id, str(begin_idx), str(end_idx)))
        
        # display_names (bool) : if True (default), the first column of each row, containing the name, is displayed.
        html_string = []
        
        # Display of the index
        index_list, marquer_list = [], [] # To indicate the index from 1 residue out of ten, and point him with a '|'
        if end_idx < begin_idx + len(str(begin_idx)):
            sequence_str, marquer_str = "",""
        else:
            # From begin_idx to first ten
            ten_idx = self.roundupperten(begin_idx)
            if ten_idx - begin_idx >= len(str(begin_idx)): # From begin_idx to first ten
                n_dash = ten_idx - begin_idx - len(str(begin_idx))
                index_partial_seq = "".join([str(begin_idx)] + ['-' for i in range(n_dash)])
                marquer_partial_seq = "".join(['|'] + [' ' for i in range(n_dash + len(str(begin_idx)) - 1)])
            else:
                n_dash = ten_idx - begin_idx
                index_partial_seq = "".join(['-' for i in range(n_dash)])
                marquer_partial_seq = "".join([' ' for i in range(n_dash)])
            index_list.append('<span style="color: black; -webkit-print-color-adjust: exact;">%s</span>' %(index_partial_seq))
            marquer_list.append('<span style="color: black; -webkit-print-color-adjust: exact;">%s</span>' %(marquer_partial_seq))

            # Then from ten to ten
            if ten_idx < end_idx:
                for i in range(math.ceil((end_idx - ten_idx)/10)):
                    index_i = ten_idx + i*10
                    n_dash  = min(index_i + 10,end_idx) - index_i - len(str(index_i))
                    index_partial_seq = "".join([str(index_i)] + ['-' for i in range(n_dash)])
                    marquer_partial_seq = "".join(['|'] + [' ' for i in range(n_dash + len(str(index_i)) - 1)])
                    index_list.append('<span style="color: black; -webkit-print-color-adjust: exact;">%s</span>' %(index_partial_seq))
                    marquer_list.append('<span style="color: black; -webkit-print-color-adjust: exact;">%s</span>' %(marquer_partial_seq))
            index_list.append('\n'), marquer_list.append('\n')
            sequence_str, marquer_str = "".join(index_list), "".join(marquer_list)
        if display_names:
            html_string.append('<span id="resid">%s%s  </span>' %('Residue Index', dic_between_space["Residue Index"]))
        html_string.append(sequence_str)
        if display_names:
            html_string.append('<span id="resid">%s%s</span>' %('               ', dic_between_space["Residue Index"])) # For correct alignment
        html_string.append(marquer_str)

        # Display of the record sequences
        to_print_record_names = set(record_i.name for record_i in self.all_records) - set([record_i for list_record in self.equal_records.values() for record_i in list_record])
        for record in self.all_records:
            if record.name in to_print_record_names:
                if display_names:
                    record_print = "%s with res :%s" %(record.name, str(record.resolution))
                    html_string.append('<span id="resid">%s A%s</span>' %(record_print, dic_between_space[record_print]))
                html_string.append("<b>%s</b>\n" % record.translated_sequence(begin_idx, end_idx, self.color_tool))
                if record.name in self.equal_records.keys():
                    if display_names:
                        html_string.append('<span id="resid">identical to : %s</span>\n' %(" - ".join(self.equal_records[record.name])))
                    else:
                        html_string.append(' \n')
        html_string.append("\n")

        return "".join(html_string)

    ## Create both html and pdf files
    def generate_html_pdf(self, dic_between_space, len_align, odir, legend):
        header, ender = self.header_html(legend)

        # Full length sequence in one time
        
        spacing_between_subwindow = "  " # The space between two concatenated subwindows
        html_string = [header]
        html_blocks = [] # ['line1', 'line2', ..., 'lineN'] To concatenate the corresponding lines together, before gluing all of them together
        for i,subwindow in enumerate(self.window):
            
            if i == 0:
                new_html_string = self.create_block_sequences(dic_between_space, subwindow[0], subwindow[1]+1)
                # First iteration : we initialize html_blocks
                html_blocks = new_html_string.split('\n')
            else:
                display_names = False # As the different rows are concatenated, we don't want to have the name of each row for each subwindow. Thus, display_names = False.
                new_html_string = self.create_block_sequences(dic_between_space, subwindow[0], subwindow[1]+1, display_names)
                # We concatenate the corresponding lines together
                html_blocks = [html_blocks[i] + spacing_between_subwindow + new_html_string.split('\n')[i] for i in range(len(html_blocks))]
        html_string.append("\n".join(html_blocks)) # Each line from html_blocks is separated by '\n'
        html_string.append(ender)
        with open("%s/%s-%s_string_alignment_interface.html" % (odir, self.prefix, self.MISA_chain_id), 'w') as html_file:
            html_file.write("".join(html_string))
        if self.verbose in [2, 3]:
            print("created %s/%s-%s_string_alignment_interface.html" % (odir, self.prefix, self.MISA_chain_id))

        # Splitted sequence, for printing purpose
        html_string = [header]
        for subwindow in self.window:
            begin_idx, end_idx = subwindow[0],min(subwindow[0] + len_align, subwindow[1]+1) # Portion of sequence currently translated
            for portion in range( math.ceil(((subwindow[1]+1)-subwindow[0]) / len_align) ):
                html_string.append(self.create_block_sequences(dic_between_space, begin_idx, end_idx))
                begin_idx += len_align
                end_idx    = min(end_idx + len_align, self.extreme_indexes[1] + 1)
        html_string.append(ender)
        """
        # To get the same splitted display as the .pdf file, but in .html format
        with open("%s/%s-%s_splitted_string_alignment_interface.html" % (odir, self.prefix, self.MISA_chain_id), 'w') as html_file:
            html_file.write("".join(html_string))
        """

        font_config = FontConfiguration()
        try:
            html = HTML(string="".join(html_string))
        except:
            pdb.set_trace()
        css = CSS(string='''
        @font-face {
            font-family: DejaVu Sans Mono;
        }
        pre { font-family: Gentium }''', font_config=font_config)
        html.write_pdf(
        "%s/%s-%s_string_alignment_interface.pdf" % (odir, self.prefix, self.MISA_chain_id), stylesheets=[css],
        font_config=font_config)
        if self.verbose in [2, 3]:
            print("created %s/%s-%s_string_alignment_interface.pdf" % (odir, self.prefix, self.MISA_chain_id))
    ## @}
    
    
##\sbl_add_package_main_class{Multiple_interface_string_alignment, SBL::Multiple_interface_string_alignment::MISA_project ,
##                            Main class, handle the calls to the different steps of the script.
##                            Input parameters:
##                              - args : cf --sbl-multiple_interface_string_alignment for the details of args
##                          }   

class MISA_project:
    
    ## \name Init 
    ## @{
    def __init__(self, args):
        self.pdir, self.odir, self.ifile, self.idir, self.rdir, self.adir, self.vdir = args.pdir, args.odir, args.ifile, args.idir, args.rdir, args.adir, args.vdir
        self.run_intervor       = args.run_intervor # A boolean to decide if intervor must be recomputed
        self.run_vorlume        = args.run_vorlume # A boolean to decide if vorlume must be recomputed
        self.verbose            = args.verbose # An int between 0 (= no output) and 3 (=maximal output) 
        self.legend             = args.legend # (bool) if True (default), the legend will be displayed
        self.coloring           = args.coloring # (str) if 'sse' : coloring is the secondary structure, if 'bsa' it's the buried surface area 
        self.prefix             = args.prefix # A prefix to put on outputfiles, default is ""
        self.all_iop            = [] # To record all the Intervor_output_parser -> intermediary step before converting them to MISA_chainid_group_processor
        self.all_mcgp           = {} # all_mcgp['A1'] = MISA_chainid_group_processor('A1') To record all the MISA_chainid_group_processor : allow to pdb_complex structure by same chain_ID
        self.pdb_id2path        = {} # pdb_id2path['6lzg'] = '../data/pdb-data/6lzg.pdb'
        self.windows            = {} # windows['rbd'] = (410, 503)
        self.all_MISA_chain_ids = [] # ['rbd', 'ace2']
        self.p                  = str(args.p) # occupancy-policy (int between 1 and 5 -> string )
        self.to_renumber        = args.to_renumber if args.to_renumber else [] # ['rbd', 'ace2'...] list with the MISA_chain_id requiring an alignment because for each of them, the chains composing it don't share the same numbering. If it's empty, we replace it by an empty list.
        self.provided_alignment = args.provided_alignment if args.provided_alignment else [] # ['rbd', ...] list with the MISA_chain_id for which a MSA is provided. If it's empty, we replace it by an empty list.
        self.coloring_value                = {} # {pdbid : {chain_name : {resid:coloring_value},...} ,...} Record the coloring value for each residue
        self.max_col_val             = args.max_col_val # (float) numerical value for the maximal coloring value per residue 
        if self.coloring == 'b_factor': # This parameter makes sense only if the coloring is 'b_factor'
            self.normalize_b_factor = args.normalize_b_factor # (int) Normalization of the b-factor 
        else:
            self.normalize_b_factor = 0
    ## @}
    ## \name Preprocessing of the data
    ## @{

# First step : After reading the input data, create one Chain_record_for_interface_string for each chain, and gather them by MISA_chain_id, into MCGP

    ## Extract the sequence at the interface for each chain of each file
    def extract_interfacial_amino_acids(self, file_specs, pdb_complexes):
        if self.verbose in [1,3]:
            print('Extraction of the sequence at the interface for each chain')
        bound_files   = [pdbid for (pdbid,bound_status) in file_specs.keys() if bound_status == 'b']
        unbound_files = [pdbid for (pdbid,bound_status) in file_specs.keys() if bound_status == 'u']

        for pdbid in bound_files:
            iop = Intervor_output_parser(pdbid, file_specs[(pdbid,'b')])
            self.all_iop.append( self.parse_intervor_output(iop, pdb_complexes) )


        self.gather_by_MISA_chain_ids()
        
        self.create_dic_consensus()

        for pdbid in unbound_files:
            iop = Intervor_output_parser(pdbid, file_specs[(pdbid,'u')])
            self.create_unbound_mcgp(iop)


# Following functions are used to create Chain_record_for_interface_strings from Intervor_output_parser

    ## Create a Chain_record_for_interface_string from one chain of an Intervor_output_parser
    def create_record_from_res_index(self, iop, chain, res_index):
        # Select all the present residues among the residues listed in res_index
        if self.verbose in [1,3]:
            print('Create Chain_record for chain %s for pbdid %s' %(chain, iop.pdbid))
        MISA_chain_id = iop.chain2intervor_partner[chain][1]
        if MISA_chain_id not in self.to_renumber:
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
            return Chain_record_for_interface_string(iop.pdbid, self.pdb_id2path[iop.pdbid], chain, MISA_chain_id, iop.chain2tag[chain], res_interface_index, res_interface_seq, iop.bound, self.verbose)
        else:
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
    def parse_intervor_output(self, iop, pdb_complexes):
        # Parse the intervor output in the self.idir directory
        intrvr_parser = shutil.which('sbl-intervor-ABW-atomic-interface-string.py')
        try:
            assert intrvr_parser != None
        except:
            print('sbl-intervor-ABW-atomic-interface-string.py not found in your PATH')
            sys.exit()
        for pdb_complex in pdb_complexes[iop.pdbid]: # {'A':'CD','B':'D'}
            cmd = "%s -f %s -p %s -q %s -d %s -m %s -o %s" % (intrvr_parser, self.pdb_id2path[iop.pdbid], pdb_complex[list(pdb_complex.keys())[0]], pdb_complex[list(pdb_complex.keys())[1]], self.idir, 'ABW', self.pdir)
            if self.verbose in [1,3]:
                print(cmd)
            os.system(cmd)
        for chain in iop.chain2tag.keys():
            iop.chain2record[chain] = self.extract_interface(iop, chain)
            iop.bound = True
        return iop


# It's more practical to gather Chain_record_for_interface_strings by MISA chain ID rather than by original file : we translate IOP into MCGP
    
    ## Rather than gathering the Chain_record_for_interface_string by complexe (with the IOP), we gather them by MISA_chain_id with the MCGP
    def gather_by_MISA_chain_ids(self):
        # First we recall all the different possible chain ids (A1, A2,..)
        intervor_partner_MISA_chain_ids = set([iop.chain2intervor_partner[key][1] for iop in self.all_iop for key in iop.chain2intervor_partner.keys()])
        self.all_MISA_chain_ids = list(intervor_partner_MISA_chain_ids)
        for MISA_chain_id in self.all_MISA_chain_ids:
            if MISA_chain_id in self.windows.keys(): # If the user has specified a special window for the display of the residues
                mcgp = MISA_chainid_group_processor(MISA_chain_id, self.prefix, self.verbose, self.windows[MISA_chain_id])
            else:
                mcgp = MISA_chainid_group_processor(MISA_chain_id, self.prefix, self.verbose, None)
            for iop in self.all_iop:
                for record in [ iop.chain2record[chain] for chain in iop.chainid2chain[MISA_chain_id]]:
                    if record.MISA_chain_id == MISA_chain_id:
                        mcgp.all_records.append(record)
            self.all_mcgp[MISA_chain_id] = mcgp


# We extract consensus sequence for each MCGP that doesn't require a renumbering
    
    ## Create a dictonary containing the consensus aa at the interface for each MISA_chain_id that has a coherent numbering of the residues(the consensus aa are defined in the paper)
    def create_dic_consensus(self):
        # We initialize the dic for each of the MCGP = each of the chain ids
        dic_occurence, dic_consensus = {}, {}
        for MISA_chain_id in self.all_MISA_chain_ids:
            if MISA_chain_id not in self.to_renumber:
                dic_occurence[MISA_chain_id] = defaultdict(list)

        # We fill dic_occurence
        for iop in self.all_iop:
            for record in iop.chain2record.values():
                if record.MISA_chain_id not in self.to_renumber:
                    for i,res_id in enumerate(record.res_interface_index):
                        dic_occurence[record.MISA_chain_id][res_id].append(record.res_interface_seq[i])
        # Then we fill dic_consensus from dic_occurence
        for MISA_chain_id in self.all_MISA_chain_ids:
            if MISA_chain_id not in self.to_renumber:
                for res_id in dic_occurence[MISA_chain_id].keys(): # We record only the most frequent aa
                    aminoacids = sorted(list(set(dic_occurence[MISA_chain_id][res_id])))
                    self.all_mcgp[MISA_chain_id].dic_consensus[res_id] = max(aminoacids, key=dic_occurence[MISA_chain_id][res_id].count) # The most common aa at this position, converted in 1-letter code


    ## For unbound files, we compare their sequence with the consensus sequence at interface if they are already correctly numbered, and add the newly created Chain_record_for_interface_string(s) to the appropriate MCGP(s)
    def create_unbound_mcgp(self, iop):
        for chain in iop.chain2tag.keys():
            MISA_chain_id = iop.chain2intervor_partner[chain][1]
            if MISA_chain_id not in self.to_renumber:
                ref_index = list(self.all_mcgp[MISA_chain_id].dic_consensus.keys()) # [417, ... ]
            else:
                ref_index = None # Will be computed later
            self.all_mcgp[MISA_chain_id].all_records.append(self.create_record_from_res_index(iop, chain, ref_index))


# Second step : Harmonize the different Chain_record_for_interface_string (by MISA_chain_id, which means by MCGP), and add supplementary information about each chain.
    
    ## Harmonize for each MCGP the sequence of each of the Chain_record_for_interface_string it contains, and add the information about missing residues and the secondary structure
    def harmonize_records(self):
        if self.verbose in [1,3]:
            print('Harmonization of the Chain_records')
        for MISA_chain_id in self.all_MISA_chain_ids:
            self.all_mcgp[MISA_chain_id].get_extreme_indexes()
            self.all_mcgp[MISA_chain_id].create_string_sequences()
            self.all_mcgp[MISA_chain_id].extract_coloring_information(self.coloring, self.coloring_value, self.normalize_b_factor, self.max_col_val)

# Third step : Create one HTML and one PDF colored file for each MISA_chain_id

    ## @}
    ## \name Output 
    ## {@
    
    ## Generate one html and one pdf file with the i-string 
    def create_output_files(self):
        if self.verbose in [1,3]:
            print('Creating output files')
        for MISA_chain_id in self.all_MISA_chain_ids:
            self.all_mcgp[MISA_chain_id].create_output_files(self.odir, self.legend)
    ## @}

 
# Fourth step : Compute the i-rmsd for each MISA_chain_id
    ## \name Compute iRMSD 
    ## @{
    ## Call the iRMSD module for each MCGP
    def compute_irmsd(self):
        if self.verbose in [1,3]:
            print('Computing i-RMSD')
        for MISA_chain_id in self.all_MISA_chain_ids:
            irmsd.Create_And_Compute_iRMSD(self.all_mcgp[MISA_chain_id], self.rdir, self.prefix, self.verbose, self.p).run()
    ## @}

############### Global run
    
    ## \name Global run
    ## @{
    ## handle the call to each function
    def run(self):
        # Parse input data
        isp = MISA_input_specification_parser(self.ifile, self.idir, self.run_intervor, self.vdir, self.run_vorlume, self.verbose, self.p, self.coloring, self.normalize_b_factor)
        file_specs, pdb_complexes, self.pdb_id2path, self.windows, self.coloring_value = isp.run()

        self.extract_interfacial_amino_acids(file_specs, pdb_complexes)
        self.harmonize_records()
        self.create_output_files()
        self.compute_irmsd()
    ## }
