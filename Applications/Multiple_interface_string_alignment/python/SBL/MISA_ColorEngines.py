import numbers
from collections import defaultdict
import matplotlib.pyplot as plt
import matplotlib as mpl
from matplotlib.colors import ListedColormap
import base64
from io import BytesIO
import numpy as np
import os
import re
import shutil
import subprocess

from Bio.PDB.DSSP import dssp_dict_from_pdb_file
from Bio.PDB import Polypeptide, PDBParser, Selection, MMCIFParser

import pdb

import warnings
#from Bio.PDB.StructureBuilder import PDBConstructionWarning
#warnings.simplefilter('ignore', PDBConstructionWarning)

#with warnings.catch_warnings():
    #warnings.simplefilter("ignore")

from SBL.PALSE import *

def structure_parser_for_file(structure_file, **kwargs):
    if structure_file.lower().endswith(('.cif', '.mmcif')):
        kwargs.pop('PERMISSIVE', None)
        return MMCIFParser(**kwargs)
    return PDBParser(**kwargs)

def structure_id_from_path(structure_file):
    return os.path.splitext(os.path.basename(structure_file))[0]

####################################################################
"""
This program contains the Color Engines. Each coloring X (for X in : SSE, BSA, Delta_ASA, B_factor) is composed from 2 classes :
- X_coloring_parser, which computes the value of the quantity X in every residue from every chain from every MISA, and record it in self.all_coloring_values.
self.all_coloring_values is a dictionnary organized as follows : {pdbid : {chain_name : {new_res_index:X_value},...} ,...}
- X_color_engine , which is the color engine of a single MISA, specializing the class Default_color_engine. It will ensure the translation of a value from X to a color, as well as the legend. Any color engine should implement at least one method "apply_coloring(self, MISA)", which associates to each record from a MISA a python3 dictionary : {new_res_index: html_color}, and one method "create_coloring_legend(self)", which returns a string corresponding to a legend.
"""
####################################################################
##\sbl_add_package_main_class{Multiple_interface_string_alignment, SBL::Multiple_interface_string_alignment::ColorbarTools,
##                            Helper class for the display of the colorbar.,
##                            Compute the colorbar associated to the coloring of a continuous numerical values (as BSA\, B Factor or Delta ASA).
##                       }

class ColorbarTools:
    ## \name Internal Methods
    ## @{

    ## Darken the colormap so it is more readable
    @staticmethod
    def darken_colorbar(cmap, darkness_parameter):
        cmap = cmap(np.arange(cmap.N))
        cmap[:,0:3] *= darkness_parameter
        cmap = ListedColormap(cmap)
        return cmap

    ## @}
    ## \name Constructions
    ## @{

    ## Convert a Matplotlib colorbar cmap according to its extreme values into an HTML fig
    @staticmethod
    def create_colorbar_img(cmap, colorbar_min_extremity, colorbar_max_extremity):
        # Create a Matplotlib fig
        fig, ax = plt.subplots(figsize=(3, 0.5))
        fig.subplots_adjust(bottom=0.5)
        norm    = mpl.colors.Normalize(vmin=colorbar_min_extremity, vmax=colorbar_max_extremity)
        cb1     = mpl.colorbar.ColorbarBase(ax, cmap=cmap,norm=norm,orientation='horizontal')

        # Record it as a temporary figure, to convert it to html
        tmpfile = BytesIO()
        fig.savefig(tmpfile, format='png')
        plt.close()
        encoded = base64.b64encode(tmpfile.getvalue()).decode('utf-8')
        return '<img src=\'data:image/png;base64,{}\'>'.format(encoded)


    ## Return a string containing the the colorbar and its associated legend
    @staticmethod
    def colorbar_legend(coloring, colorbar_parameters):
        # colorbar_parameters contains a list of tuples. Each of them correspond to one color bar, and is organized as follows :
        # (cmap, colorbar_min_extremity, colorbar_max_extremity, associated_legend)
        coloring_legend = []
        #coloring_legend.append('<i><b><u>Color scheme for the %s coloring:</u></b></i> \n' % coloring)
        coloring_legend.append('<span style="color: %s; -webkit-print-color-adjust: exact;">%s</span> ' % (mpl.colors.to_hex('dimgrey'), '\nIn dark grey, residues with missing data for coloring\n\n'))
        for colorbar_parameters_tuple in colorbar_parameters:
            cmap                   = colorbar_parameters_tuple[0]
            colorbar_min_extremity = colorbar_parameters_tuple[1]
            colorbar_max_extremity = colorbar_parameters_tuple[2]
            colorbar_legend        = colorbar_parameters_tuple[3]
            img = ColorbarTools.create_colorbar_img(cmap, colorbar_min_extremity, colorbar_max_extremity)
            coloring_legend.append("%s \n %s \n" % (colorbar_legend, img))
        coloring_legend.append('\n\n')
        return "".join(coloring_legend)

    ## @}

####################################################################
##\sbl_add_package_main_class{Multiple_interface_string_alignment, SBL::Multiple_interface_string_alignment::Default_color_engine,
##                            Common skeleton of every color engine.,
##                            Any color engine share this common architecture. Any new color engine should also (re)implement those methods.
##                       }
class Default_color_engine:

    ## \name Constructions
    ## @{

    ## Default constructor
    def __init__(self, coloring_parser):
        # coloring_parser gathers the coloring data for all the residues from all the chains in one single dictionary : coloring_value
        # coloring_parser.coloring_value = {pdbid : {chain_name : {new_res_index:coloring_value},...} ,...}
        self.verbose                 = coloring_parser.verbose
        self.all_coloring_values     = coloring_parser.all_coloring_values
        self.coloring                = 'Default'
        self.legend                  = 'Default coloring' # For the legend of the figure
        # For coloring with numerical values (BSA, Delta_ASA, B_factor but not SSE), the extreme values
        self.all_coloring_values_min = 0.0
        self.all_coloring_values_max = 0.0


    ## Initialize the cmap
    def initialize_cmap(self):
        darkness_parameter = 0.8
        self.cmap          = ColorbarTools.darken_colorbar(mpl.cm.autumn.reversed(), darkness_parameter)


    ## Return a string containing the coloring associated to the colorbar
    def create_coloring_legend(self):
        # Then create a tuple containing the data for the coloring legend : (cmap, colorbar_min_extremity, colorbar_max_extremity, associated_legend)
        colorbar_min_extremity    = self.all_coloring_values_min
        colorbar_max_extremity    = self.all_coloring_values_max
        cmap_legend               = self.legend
        colorbar_parameters_tuple = (self.cmap, colorbar_min_extremity, colorbar_max_extremity, cmap_legend)
        coloring_legend           = ColorbarTools.colorbar_legend(self.coloring, [colorbar_parameters_tuple]) # Argument is a list of tuples
        return coloring_legend


    ## @}
    ## \name Internal Methods
    ## @{

    # Apply the coloring only to the residues of interest
    # It restricts the coloring data gathered by the coloring_parser (containing the coloring data for every residue from every record) to the residues of interest

    ## Handle the call to the different subfunctions
    def apply_coloring(self, MISA):
        self.extract_coloring_value_MISA(MISA) # Create a map coloring_value for each record, contains the restriction of self.all_coloring_values to the residues of this record
        self.initialize_cmap()
        self.apply_coloring_to_letter(MISA) # Create a map color, converting the coloring value into a color

    ## Add the coloring to each chain of the MISA
    def extract_coloring_value_MISA(self, MISA):
        for chain_name in MISA.header['name']:
            self.add_coloring_to_chain(MISA, chain_name)


    ## Extract and store the coloring value for each residue
    # The residue without coloring information receive the N tag for None. Store the extreme (numerical) values for the coloring information.
    def add_coloring_to_chain(self, MISA, chain_name):
        # self.all_coloring_values = {pdbid : {chain_name : {new_res_index:coloring_value},...} ,...}
        if self.verbose in [1,3]:
            print('extract %s coloring for %s' % (self.coloring, chain_name))
        for new_res_index in MISA.residue_mapping.new_resids: # set of all the residues to display
            if (new_res_index in MISA.interface_oneside.I[chain_name].keys()) or (new_res_index in MISA.interface_pool.P.keys()) or (self.coloring == 'SSE'): # We color only the residue at the interface for more readibility
                try: # If the residue has a coloring value
                    MISA.coloring_value[chain_name][new_res_index] = self.all_coloring_values[MISA.header['pdbid'][chain_name]][MISA.header['chain'][chain_name]][MISA.residue_mapping.new2old[chain_name][new_res_index]]
                    if isinstance(MISA.coloring_value[chain_name][new_res_index], numbers.Number): # If the coloring_values is numerical, we update the extreme coloring values
                        if MISA.coloring_value[chain_name][new_res_index] > self.all_coloring_values_max:
                            self.all_coloring_values_max = MISA.coloring_value[chain_name][new_res_index]
                        if MISA.coloring_value[chain_name][new_res_index] < self.all_coloring_values_min:
                            self.all_coloring_values_min = MISA.coloring_value[chain_name][new_res_index]
                except: # If there is a missing coloring value
                    MISA.coloring_value[chain_name][new_res_index] = 'N' # For None
            else:
                MISA.coloring_value[chain_name][new_res_index] = 'N'


    ## Apply visual cues for interface presence and consensus-only residues
    def apply_interface_display_style(self, MISA, chain_name, new_res_index):
        if new_res_index in MISA.interface_oneside.I.get(chain_name, {}):
            MISA.interface_string.i_string[chain_name][new_res_index] = '<span class="misa-interface-present">%s</span>' % MISA.interface_string.i_string[chain_name][new_res_index]
        if new_res_index in MISA.interface_string.i_string[chain_name]['italic'] :
            MISA.interface_string.i_string[chain_name][new_res_index] = '<i>%s</i>' % MISA.interface_string.i_string[chain_name][new_res_index]


    ## Color each letter accordingly to its coloring value
    def apply_coloring_to_letter(self, MISA):
        for chain_name in MISA.header['name']:
            for new_res_index in MISA.residue_mapping.new_resids:
                color = self.color_letter(MISA.coloring_value[chain_name][new_res_index])
                MISA.interface_string.i_string[chain_name][new_res_index] = '<span style="color: %s; -webkit-print-color-adjust: exact;">%s</span>' % (color,MISA.interface_string.i_string[chain_name][new_res_index])
                self.apply_interface_display_style(MISA, chain_name, new_res_index)


    ## Return the hexadecimal color of a letter according to its coloring value
    def color_letter(self, coloring_value):
        if coloring_value == 'N': # If the coloring value is unknown, we display it in dimgrey
            color = mpl.colors.to_hex('dimgrey')
        else:
            if self.all_coloring_values_max > self.all_coloring_values_min: # Regular case
                color = mpl.colors.to_hex(self.cmap((coloring_value - self.all_coloring_values_min) / (self.all_coloring_values_max - self.all_coloring_values_min)))
            else: # Degenerate case : avoid the division by zero
                color = mpl.colors.to_hex(self.cmap(self.all_coloring_values_min))
        return color

    ## @}

####################################################################
##\sbl_add_package_main_class{Multiple_interface_string_alignment, SBL::Multiple_interface_string_alignment::SSE_coloring_parser,
##                            Gather the SSE value for every MISA.,
##                            Extract the information on the secondary structure as computed by DSSP.
##                       }
class SSE_coloring_parser:

    ## \name Constructions
    ## @{

    ## Default constructor
    def __init__(self, verbose, pdb_id2path):
        self.verbose     = verbose
        self.pdb_id2path = pdb_id2path # Dic : pdb_id2path['6lzg'] = '../data/pdb-data/6lzg.pdb'
        self.extract_coloring_data_for_all_residues() # Create the dic self.all_coloring_values

    ## @}
    ## \name Internal Methods
    ## @{

    # Gather the DSSP data

    ## Extract the secondary structure for each residue and return a Python dictionary
    def extract_coloring_data_for_all_residues(self):
        if self.verbose in [1, 3]:
            print('extracting SSE coloring')
        self.all_coloring_values = defaultdict(dict) # {pdbid : {chain_name : {new_res_index:sse_value},...} ,...}
        for pdbid, pdbfile in self.pdb_id2path.items():
            dssp_dict = self.dssp_dict_from_pdb_file(pdbfile) # dssp_dict[('A',(' ', 1, ' '))] = ('F', '-', 86, -121.2, 127.9, 1546, -2, -0.3, -84, -0.1, -119, -0.2, -2, -0.0) : contains all the information on the sse in DSSP format
            p = structure_parser_for_file(pdbfile, QUIET=True, PERMISSIVE=True)
            structure = p.get_structure('X', pdbfile)
            model = structure[0]
            for chain in model:
                chain_name = chain.get_id() # 'A'
                self.all_coloring_values[pdbid][chain_name] = {}
                for residue in chain.get_residues():
                    self.extract_secondary_structure_residue(dssp_dict, pdbid, chain_name,residue)


    ## Extract the secondary structure for each residue from the PDB file in the DSSP convention and record it in the dictionary containing the SSE values for each residue
    def extract_secondary_structure_residue(self, dssp_dict, pdbid, chain_name, residue):
        try : # If the residue is present
            self.all_coloring_values[pdbid][chain_name][residue.id] = dssp_dict[(chain_name, residue.id)][1] if dssp_dict[(chain_name, residue.id)][1] != '-' else 'O' # In case of '-' character for Other, we replace it by 'O'
        except: # If the residue is missing
            self.all_coloring_values[pdbid][chain_name][residue.id] = 'N'

    ## Run DSSP using the v4+
    # todo sikao/frederic later: write a functin calling dssp and checking components.cif is found on the system:
    # strace -e openat mkdssp --output-format=dssp 6waq.pdb 2>&1 | grep components.cif
    # EXMAPLE CALL: NOT FOUND => THE user should be informed and install it
    # exple: openat(AT_FDCWD, "/usr/local/share/libcifpp/components.cif", O_RDONLY) = 4
    def dssp_dict_from_pdb_file(self, pdbfile):
        with warnings.catch_warnings(record=True) as dssp_v4_warnings:
            warnings.filterwarnings("ignore", message="parse error at line 1: This file does not seem to be an mmCIF file", category=UserWarning)

            dssp_exe = shutil.which("mkdssp") or shutil.which("dssp")
            if dssp_exe is None:
                raise FileNotFoundError("Neither 'mkdssp' nor 'dssp' found in PATH")

            version_string = subprocess.check_output([dssp_exe, "--version"], text=True)
            version_match = re.search(r"(\d+(?:\.\d+)*)", version_string)
            if version_match is None:
                raise RuntimeError("Could not determine DSSP version from: %s" % version_string.strip())
            dssp_version = version_match.group(1)
            dssp_version_tuple = tuple(int(part) for part in dssp_version.split("."))

            # check if the version is 4 or higher
            if dssp_version_tuple < (4,):
                raise SystemExit(
                    "DSSP version %s is lower than 4.0. Please upgrade mkdssp/DSSP to version 4 or newer."
                    % dssp_version
                )
            else:
                # the following may fail if (mk)dssp fails on pdbfile, then: exit and ask the user to provide a cif file
                try:
                    dssp_dict, dssp_keys = dssp_dict_from_pdb_file(pdbfile, dssp_exe, dssp_version)
                except Exception as dssp_error:
                    raise RuntimeError(
                        "DSSP %s failed on '%s'. Please provide a CIF/mmCIF file for this structure."
                        % (dssp_version, pdbfile)
                    ) from dssp_error

        for warning in dssp_v4_warnings:
            warnings.warn(warning.message, warning.category)
        return dssp_dict

    ## @}

####################################################################
##\sbl_add_package_main_class{Multiple_interface_string_alignment, SBL::Multiple_interface_string_alignment::SSE_color_engine,
##                            Apply the SSE coloring to each residue,
##                            SSE can take 8 different values\, each of them being associated to a different color.
##                       }
class SSE_color_engine(Default_color_engine):
    ## \name Constructions
    ## @{

    ## Default constructor containing the correspondence between DSSP value and coloring
    def __init__(self, coloring_parser):
        Default_color_engine.__init__(self, coloring_parser)
        self.coloring    = 'SSE'
        self.legend      = 'SSE coloring'
        # The SSE are recorded with letters : these two dictionaries record the correspondence with the meaning, and with the associated color.
        self.sse2meaning = {'H' : '4-turn helix', 'B' : 'Isolated beta-bridge residue', 'E' : 'Extended strand', 'G' : '3-turn helix', 'I' : '5-turn helix', 'T' : 'Hydrogen bonded turn', 'S' : 'Bend', 'P' : 'Poly-proline helix', 'O' : 'Other', 'N' : 'Missing Residue'}
        self.sse2color   = {'G' : '#E88E04', 'H' : '#E84904', 'I' : '#E80704', 'B' : '#0476E8', 'E' : '#0E04E8', 'S' : '#8CD102','T' : '#029335', 'P' : '#FFC0CB', 'O' : '#633604',  'N' : '#636563'}

    # Create the legend from the dictionnary with the correspondence between DSSP value and associated color

    ## Return a string containing the legend corresponding to SSE coloring
    def create_coloring_legend(self):
        coloring_legend = []
        coloring_legend.append('\n\n')
        n_items_by_row = 5 # Number of legend items by row
        for i,(key,val) in enumerate(self.sse2color.items()):
            #header.append('#%s { \ncolor: %s;\n font-family: DejaVu Sans Mono; \n;font-size: 10px\n; line-height: small\n   } \n' % (key,val))
            if i % n_items_by_row == 0:
                coloring_legend.append('\n')
            coloring_legend.append('<span style="color: %s; -webkit-print-color-adjust: exact;">%s</span>  -  ' % (val,self.sse2meaning[key]))
        coloring_legend.append('\n\n')
        return "".join(coloring_legend)

    ## @}
    ## \name Internal Methods
    ## @{

    # Apply the coloring only to the residues of interest

    def apply_coloring(self, MISA):
        self.extract_coloring_value_MISA(MISA) # Create a map coloring_value for each record, contains the restriction of self.all_coloring_values to the residues of this record
        self.apply_coloring_to_letter(MISA) # Create a map color, converting the coloring value into a color

    ## Return the hexadecimal color of a letter according to it's secondary structure value
    def color_letter(self, sse_value):
        return self.sse2color[sse_value]

    ## @}

####################################################################
##\sbl_add_package_main_class{Multiple_interface_string_alignment, SBL::Multiple_interface_string_alignment::BSA_coloring_parser,
##                            Gather the BSA value for every MISA.,
##                            Extract the information on the Buried Surface Area as computed by intervor.
##                       }
class BSA_coloring_parser:
    ## \name Constructions
    ## @{

    ## Default constructor
    def __init__(self, verbose, idir):
        self.verbose = verbose
        self.idir    = idir # Directory containing the intervor files
        self.extract_coloring_data_for_all_residues() # Create the dic self.all_coloring_values

    ## @}
    ## \name Internal Methods
    ## @{

    ## Parse the filename from the output files produced by intervor and extract the buried surface area
    # Those files are located in self.idir
    def extract_coloring_data_for_all_residues(self):
        if self.verbose in [1, 3]:
            print('Extracting buried surface area (bsa) from the intervor files')
        self.all_coloring_values = defaultdict(dict) # {pdbid : {chain_name : {new_res_index:bsa},...} ,...}
        # to parse : sbl-intervor-ABW-atomic__radius_water_1dot4__f_6m17__P_E__P_B___alpha_0__AB__buried_surface_area.xml
        re_filename = re.compile(r"__f_(.*?)(?:__p_[^_]+)?__P_([A-Za-z0-9]+)__P_([A-Za-z0-9]+)")
        for r, d, f in os.walk(self.idir):
            for ifn in f:
                if 'buried_surface_area.xml' in ifn:
                    rem = re_filename.search(ifn)
                    if rem:
                        pdbid, chains_intervor_partnerA, chains_intervor_partnerB = structure_id_from_path(rem.group(1)), list(rem.group(2)), list(rem.group(3))
                        try:
                            assert len(pdbid) > 0 and len(chains_intervor_partnerA) > 0 and len(chains_intervor_partnerB) > 0
                        except :
                            print("Problem for reading the intervor output file containing the buried surface area for %s" % ifn)
                        all_chains = chains_intervor_partnerA + chains_intervor_partnerB
                        database = PALSE_xml_DB()
                        database.load_from_directory(self.idir, ifn)
                        # particles/atoms with a non-zero buried surface area
                        particles_bsa = database.get_all_elements_from_database("bsa_per_particle/item")[0]
                        for chain in all_chains :
                            self.all_coloring_values[pdbid][chain] = {}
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
                                residue   = (' ', res_id, ' ') # We assume that there is no insertion
                                self.all_coloring_values[pdbid][chain][residue] = bsa_resid
                                total_bsa += bsa_resid
                            if self.verbose in [1, 3]:
                                print("Total buried surface area for chain %s from file %s is %s " %(chain, pdbid, str(total_bsa)))
    ## @}

####################################################################
##\sbl_add_package_main_class{Multiple_interface_string_alignment, SBL::Multiple_interface_string_alignment::BSA_color_engine,
##                            Apply the BSA coloring to each residue.,
##                            As the BSA only makes sense for the bound structure\, it is only displayed for them.
##                       }
class BSA_color_engine(Default_color_engine):
    ## \name Constructions
    ## @{

    ## Default constructor
    def __init__(self, coloring_parser):
        Default_color_engine.__init__(self, coloring_parser)
        self.coloring       = 'BSA'
        self.legend         = 'Buried Surface Area (BSA) (in Å<sup>2</sup>)'

    ## @}
    ## \name Internal Methods
    ## @{

    # Apply the coloring only to the residues of interest and only to the bound chains

    ## First filter the unbound chains to keep only the bound chains and then apply the BSA coloring
    def extract_coloring_value_MISA(self, MISA):
        # We use list comprehension to apply self.add_coloring_to_chain to all the bound records (no BSA in the unbound structures)
        unbound_chains = sorted([chain_name for chain_name, bound_status in MISA.header['bound'].items() if not bound_status] , reverse=True)
        for unbound_chain in unbound_chains :
            MISA.remove_chain_from_MISA(unbound_chain)
        for chain_name in MISA.header['name']:
            self.add_coloring_to_chain(MISA, chain_name)
        self.compute_total_bsa(MISA)


    # Create the legend

    ## For each residue sum the BSA over all the residues at the interface
    def compute_total_bsa(self, MISA):
        total_bsa_per_chain = [] # ["record_name : bsa = X", ".."]
        for chain_name in MISA.header['name']:
            total_bsa = 0
            for new_res_index in MISA.residue_mapping.new_resids:
                try : # If the BSA exists and/or is a numerical value
                    total_bsa += MISA.coloring_value[chain_name][new_res_index]
                except: # Unkown value
                    pass
            total_bsa_per_chain.append("%s : total bsa = %.2f Å<sup>2</sup> " % (chain_name, total_bsa))
        nb_displayed_bsa_per_line = 2
        total_bsa_legend = []
        for i, record_bsa_legend in enumerate(total_bsa_per_chain):
            if i % nb_displayed_bsa_per_line == 0 and i > 0:
                total_bsa_legend.append("\n")
            total_bsa_legend.append("| ")
            total_bsa_legend.append(record_bsa_legend)

        # Carriage return after the display of the total_bsa
        if total_bsa_legend[-1] != "\n":
            total_bsa_legend.append("\n")

        self.total_bsa_legend = "".join(total_bsa_legend)


    ## Return a string containing the coloring associated to the BSA
    def create_coloring_legend(self):
        # Then create a tuple containing the data for the coloring legend : (cmap, colorbar_min_extremity, colorbar_max_extremity, associated_legend)
        colorbar_min_extremity    = self.all_coloring_values_min
        colorbar_max_extremity    = self.all_coloring_values_max
        cmap_legend               = self.legend
        colorbar_parameters_tuple = (self.cmap, colorbar_min_extremity, colorbar_max_extremity, cmap_legend)
        colorbar_legend           = ColorbarTools.colorbar_legend(self.coloring, [colorbar_parameters_tuple]) # Argument is a list of tuples
        colorbar_legend           = colorbar_legend[:-2] # To suppress the '\n\n'
        coloring_legend           = "\n".join([colorbar_legend, self.total_bsa_legend])
        return coloring_legend

    ## @}

####################################################################
##\sbl_add_package_main_class{Multiple_interface_string_alignment, SBL::Multiple_interface_string_alignment::Delta_ASA_coloring_parser,
##                            Gather the Accessible Surface Area for each MISA.,
##                            Extract the information on the ASA as computed by vorlume.
##                       }
class Delta_ASA_coloring_parser:
    ## \name Constructions
    ## @{

    ## Default constructor
    def __init__(self, verbose, vdir):
        self.verbose = verbose
        self.vdir    = vdir # Directory containing vorlume output files
        self.extract_coloring_data_for_all_residues() # Create the dictionnary self.all_coloring_values

    ## @}
    ## \name Internal Methods
    ## @{

    ## Parse the filename from the output files produced by vorlume to extract the accessible surface area
    def extract_coloring_data_for_all_residues(self):
        if self.verbose in [1, 3]:
            print('Extracting accessible surface area (asa) from the xml files')
        self.all_coloring_values = defaultdict(dict) # {pdbid : {chain_name : {new_res_index:asa},...} ,...}
        # to parse : sbl-vorlume-pdb__radius_water_1dot4__f_6crw__alpha_0__sample_eps_1__residues_volume.xml
        # and : pdbid_6waq__loaded_chains_B__residues_volume.xml
        re_default_filename = re.compile(r"__f_(.*?)(?:__loaded_chains_([A-Za-z0-9]+))?(?:__p_[^_]+)?__alpha")
        re_prefixed_filename = re.compile(r"^pdbid_(.*?)__loaded_chains_([A-Za-z0-9]+)__residues_volume\.xml$")
        for r, d, f in os.walk(self.vdir):
            for ifn in f:
                if 'residues_volume.xml' in ifn:
                    rem = re_prefixed_filename.search(ifn) or re_default_filename.search(ifn)
                    if rem:
                        #pdbid, chains = rem.group(1), rem.group(2)
                        pdbid = structure_id_from_path(rem.group(1))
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
                            self.all_coloring_values[pdbid][chain] = {}
                            # grab all resids with a non-zero asa from the chain
                            filtered_by_chain = database.filter_elements_by_data_values_equal_to(particles_asa, "chain_identifier", chain)
                            res_ids = database.get_all_data_values_from_elements(filtered_by_chain,"residue_sequence_number", int)
                            res_ids_list = sorted(list(set(PALSE_DS_manipulator.convert_listoflists_to_list(res_ids))))
                            for res_id in res_ids_list:
                                # For each of these resids, get its asa
                                res_id_element = database.filter_elements_by_data_values_equal_to(filtered_by_chain, "residue_sequence_number", str(res_id))
                                asa_res_id     = PALSE_DS_manipulator.convert_listoflists_to_list(database.get_all_data_values_from_elements(res_id_element, "area", float))[0]
                                residue        = (' ', res_id, ' ') # We assume that there is no insertion
                                self.all_coloring_values[pdbid][chain][residue] = asa_res_id
                        if self.verbose in [1, 3]:
                            print("Accessible surface area for chain %s from file %s is %s " %(chain, pdbid, self.all_coloring_values[pdbid][chain]))

    ## @}

####################################################################
##\sbl_add_package_main_class{Multiple_interface_string_alignment, SBL::Multiple_interface_string_alignment::Delta_ASA_color_engine,
##                            Apply the Delta ASA coloring to each residue.,
##                            The Delta ASA value is computed using the mean ASA over the unbound structure of the MISA.
##                       }
class Delta_ASA_color_engine(Default_color_engine):
    ## \name Constructions
    ## @{

    ## Default constructor
    def __init__(self, coloring_parser):
        Default_color_engine.__init__(self, coloring_parser)
        self.coloring       = 'Delta_ASA'
        self.legend         = 'Delta_ASA coloring (Å<sup>2</sup>)'
        self.min_asa        = 0.0
        self.max_asa        = 0.0
        self.min_delta_asa  = 0.0
        self.max_delta_asa  = 0.0
        self.mean_asa       = {}

    ## @}
    ## \name Internal Methods
    ## @{

    ## Extract ASA from each chain and compute Delta ASA
    def extract_coloring_value_MISA(self, MISA):
        for chain_name in MISA.header['name']:
            self.add_coloring_to_chain(MISA, chain_name)
        self.compute_mean_asa(MISA)
        self.compute_delta_asa(MISA)


    ## Compute the mean accessible surface area among the different unbound structures if they do exist
    def compute_mean_asa(self, MISA):
        dic_all_asa = defaultdict(list) # {new_res_index:[new_index1,...]}
        dic_mean_asa = {}
        for chain_name in MISA.header['name']:
            if not MISA.header['bound'][chain_name]: # If the structure is unbound
                for new_res_index, asa in MISA.coloring_value[chain_name].items():
                    if asa != 'N': # If asa different from None
                        dic_all_asa[new_res_index].append(asa)
                        if   asa < self.min_asa:
                            self.min_asa = asa
                        elif asa > self.max_asa:
                            self.max_asa = asa
        for new_res_index in dic_all_asa.keys():
            dic_mean_asa[new_res_index] = sum(dic_all_asa[new_res_index])/len(dic_all_asa[new_res_index])
        self.mean_asa = dic_mean_asa


    ## Compute the difference between the mean accessible surface area for each position of each record and the actual accessible surface area value
    def compute_delta_asa(self, MISA):
        # Record the extreme values for delta_asa
        for chain_name in MISA.header['name']:
            if MISA.header['bound'][chain_name]: # We compute delta_asa only for the bound structures
                for new_res_index, asa in MISA.coloring_value[chain_name].items():
                    if asa != 'N': # If asa different from None
                        try: # if self.mean_asa[new_res_index] exists
                            MISA.coloring_value[chain_name][new_res_index] = asa - self.mean_asa[new_res_index]

                            if MISA.coloring_value[chain_name][new_res_index] < self.min_delta_asa:
                                self.min_delta_asa = MISA.coloring_value[chain_name][new_res_index]
                            elif MISA.coloring_value[chain_name][new_res_index] > self.max_delta_asa:
                                self.max_delta_asa = MISA.coloring_value[chain_name][new_res_index]
                        except: # The residue didn't exist among the unbound structures <=> self.mean_asa[new_res_index] did not exist
                            MISA.coloring_value[chain_name][new_res_index] = 'B'


    ## Apply either ASA or Delta ASA coloring to each chain\, depending of its bound status
    def apply_coloring_to_letter(self, MISA):
        for chain_name in MISA.header['name']:
            for new_res_index in MISA.residue_mapping.new_resids:
                color = self.color_letter(MISA.coloring_value[chain_name][new_res_index], MISA.header['bound'][chain_name])
                MISA.interface_string.i_string[chain_name][new_res_index] = '<span style="color: %s; -webkit-print-color-adjust: exact;">%s</span>' % (color,MISA.interface_string.i_string[chain_name][new_res_index])
                self.apply_interface_display_style(MISA, chain_name, new_res_index)


    ## Return the hexadecimal color of a letter according to its coloring value
    def color_letter(self, color_value, bound):
        # bound is a boolean indicating if the chain_record is bound
        # It allows to decide if the letter will be colored according to its Delta_ASA (if bound) or according to its ASA (if unbound)
        if color_value == 'N': # If the coloring value is unknown, we display it in dimgrey
            color = mpl.colors.to_hex('dimgrey')
        elif color_value == 'B': # If we had no reference value for the accessible surface area of the residue, we display it in darkgrey
            color = mpl.colors.to_hex('darkgrey')
        elif not bound: # We display the ASA for unbound structures
            if self.max_asa > self.min_asa: # Regular case
                color = mpl.colors.to_hex(self.cmap_asa((color_value - self.min_asa) / (self.max_asa - self.min_asa)))
            else: # Degenerate case
                color = mpl.colors.to_hex(self.cmap_asa(self.min_asa))
        else : # We display delta ASA for bound structures
            if self.max_delta_asa > self.min_delta_asa: # Regular case
                color = mpl.colors.to_hex(self.cmap_d_asa((color_value - self.min_delta_asa) / (self.max_delta_asa - self.min_delta_asa)))
            else: # Degenerate case
                color = mpl.colors.to_hex(self.cmap_d_asa(0))
        return color

    # Create the legend

    ## Create a bi colormap for the negative and the positive values of Delta ASA
    def bi_cmap_for_delta_asa(self):
        # It corresponds to the fusion of two cmaps (one for the negative values, one for the positive values)
        cmap_neg = mpl.cm.winter # cmap for negative values in delta_asa
        cmap_pos = mpl.cm.spring # cmap for positive values in delta_asa

        # We fusion both cmaps proportionnaly to self.min_delta_asa and self.max_delta_asa, so 0 correspond to the interface between both cmaps.
        # We compute the proportionnal length (= nb of colors, with a total number of colors = 10000 colors) from the two colorbars : the first one goes from min_delta_asa to 0, and the second from 0 to max_delta_asa
        if self.min_delta_asa < self.max_delta_asa: # Regular case
            proportion_length_1 = int(((0 - self.min_delta_asa) / (self.max_delta_asa - self.min_delta_asa))*100000)
            proportion_length_2 = 100000 - proportion_length_1
            colors_neg          = cmap_neg( np.linspace(0., 1, proportion_length_1))
            colors_pos          = cmap_pos(np.linspace(0., 1, proportion_length_2))
            colors              = np.vstack((colors_neg, colors_pos)) # Fusion
            cmap_d_asa          = mpl.colors.LinearSegmentedColormap.from_list('colormap', colors)
        else: # Degenerate case : the delta_asa is (probably) always zero
            cmap_d_asa          = mpl.cm.winter.reversed()
        return cmap_d_asa


    ## Initialize the colormaps for the Delta ASA and for the ASA
    def initialize_cmap(self):
        # First the coloring associated to Delta_ASA (bound structures)
        cmap_d_asa         = self.bi_cmap_for_delta_asa() # A fusion of one cmap for the positive values, and another one for the negative values
        darkness_parameter = 1.0
        self.cmap_d_asa    = ColorbarTools.darken_colorbar(cmap_d_asa, darkness_parameter)
        # Second the coloring associated to ASA (unbound structures)
        darkness_parameter = 0.8
        self.cmap_asa      = ColorbarTools.darken_colorbar(mpl.cm.autumn.reversed(), darkness_parameter)

    ## Return a string containing the coloring associated to Delta ASA (for the bound structures) and to ASA (for the unbound structures)
    def create_coloring_legend(self):

        # First the coloring associated to Delta_ASA (bound structures)
        # Create the associated tuple for displaying the legend: (cmap, colorbar_min_extremity, colorbar_max_extremity, associated_legend)
        colorbar_d_asa_min_extremity    = self.min_delta_asa
        colorbar_d_asa_max_extremity    = self.max_delta_asa
        cmap_d_asa_legend               = 'Bound structures : <span style="color: %s; -webkit-print-color-adjust: exact;">In light grey residues in bound structure for which miss corresponding ASA values in the unbound structures</span>\n Per residue i, delta_ASA = ASA[i] - mean(ASA[i]) (mean is computed using the unbound structures) (in Å<sup>2</sup>)\n' % mpl.colors.to_hex('darkgrey')
        colorbar_d_asa_parameters_tuple = (self.cmap_d_asa, colorbar_d_asa_min_extremity, colorbar_d_asa_max_extremity, cmap_d_asa_legend)

        # Second the coloring associated to ASA (unbound structures)
        # Create the associated tuple for displaying the legend: (cmap, colorbar_min_extremity, colorbar_max_extremity, associated_legend)
        colorbar_asa_min_extremity      = self.min_asa
        colorbar_asa_max_extremity      = self.max_asa
        cmap_asa_legend                 = 'Unbound structures : Accessible Surface Area (ASA) (in Å<sup>2</sup>)'
        colorbar_asa_parameters_tuple   = (self.cmap_asa, colorbar_asa_min_extremity, colorbar_asa_max_extremity, cmap_asa_legend)

        # Third, create the legend
        colorbar_parameters_tuple_list  = [colorbar_d_asa_parameters_tuple, colorbar_asa_parameters_tuple]
        coloring_legend                 = ColorbarTools.colorbar_legend(self.coloring, colorbar_parameters_tuple_list)
        return coloring_legend

    ## @}

####################################################################
##\sbl_add_package_main_class{Multiple_interface_string_alignment, SBL::Multiple_interface_string_alignment::B_factor_coloring_parser,
##                            Gather the B factor value for every MISA.,
##                            Extract the information from the PDB file and eventually normalize the B factor if the option was specified by the user.
##                       }
class B_factor_coloring_parser:
    ## \name Constructions
    ## @{

    ## Default constructor
    def __init__(self, verbose, pdb_id2path, normalize_b_factor):
        self.verbose            = verbose
        self.pdb_id2path        = pdb_id2path
        self.normalize_b_factor = normalize_b_factor
        self.extract_coloring_data_for_all_residues()

    ## Extract the mean B Factor per residue from PDB files and eventually normalize it
    def extract_coloring_data_for_all_residues(self):
        if self.verbose in [1, 3]:
            print('extracting B-factor coloring')
        self.all_coloring_values = defaultdict(dict) # {pdbid : {chain_name : {new_res_index:b_factor},...} ,...}
        for pdbid, pdbfile in self.pdb_id2path.items():
            p = structure_parser_for_file(pdbfile, QUIET=True)
            structure = p.get_structure('X', pdbfile)
            model = structure[0]
            for chain in model:
                chain_name = chain.get_id() # 'A'
                self.all_coloring_values[pdbid][chain_name] = {}
                all_b_factor_chain = [] # Record all the b_factor from a chain, to then standardize it (in term of mean and variance)
                for residue in chain.get_residues():
                    b_factor_res = self.extract_b_factor_residue(pdbid, chain_name, residue)
                    if isinstance(b_factor_res, numbers.Number):
                        all_b_factor_chain.append(b_factor_res)

                if self.normalize_b_factor == 1 and len(all_b_factor_chain) > 0: # standardization
                    b_factor_mean, b_factor_std = np.mean(all_b_factor_chain), np.std(all_b_factor_chain)
                    for residue in chain.get_residues():
                        self.all_coloring_values[pdbid][chain_name][residue.id] = (self.all_coloring_values[pdbid][chain_name][residue.id] - b_factor_mean) / b_factor_std


    ## Extract the B factor for one residue and record it in the dictionary containing the B factor values for each residue
    def extract_b_factor_residue(self, pdbid, chain_name, residue):
        res_b_factor          = [] # b-factor of the atoms from the residue
        for atom in Selection.unfold_entities(residue, 'A'): # Extract all the atoms from the residue
            if atom.element != 'H': # We don't select the hydrogens, as they aren't here most of the time
                try: # In old pdb files, direct access to b_factor
                    res_b_factor.append(float(atom.get_bfactor()))
                except:
                    try : # In new pdb files, access to the ANISOU matrix and convert it to isotropic B-factor by taking the average of the eigenvalues
                        anisou = atom.get_anisou()
                        anisou = [float(anisou[i]) for i in anisou]
                        res_b_factor.append(sum(anisou[:3])/3) # Arithmetic mean of the diagonal values
                    except:
                        if self.verbose in [1, 3]:
                            print('Error in the extraction of the b_factor of %s - chain %s - residue %s%s' %(pdbid, chain_name, index, insertion_code))
        if len(res_b_factor) == 0: # No B factor for any of the atoms of the residue
            self.all_coloring_values[pdbid][chain_name][residue.id] = 'N'
        else:
            if self.verbose in [1, 3]:
                print('No B factor for residue %s from chain %s from pdb file %s' %(str(residue.id), chain_name, pdbid))
            self.all_coloring_values[pdbid][chain_name][residue.id] = sum(res_b_factor)/len(res_b_factor)
        return self.all_coloring_values[pdbid][chain_name][residue.id]

    ## @}

####################################################################
##\sbl_add_package_main_class{Multiple_interface_string_alignment, SBL::Multiple_interface_string_alignment::B_factor_color_engine,
##                            Apply the B factor coloring to each residue.,
##                            Eventually normalize it according to the option specified by the user.
##                       }
class B_factor_color_engine(Default_color_engine):
    ## \name Constructions
    ## @{

    ## Default constructor
    def __init__(self, coloring_parser):
        Default_color_engine.__init__(self, coloring_parser)
        self.coloring           = 'B_factor'
        self.legend             = 'B-Factor (in Å<sup>2</sup>)'
        self.normalize_b_factor = coloring_parser.normalize_b_factor


    ## @}
    ## \name Internal Methods
    ## @{

    ## Gather the necessary B factor for the coloring of each chain and normalize it if specified
    def extract_coloring_value_MISA(self,MISA):
        for chain_name in MISA.header['name']:
            self.add_coloring_to_chain(MISA, chain_name)
            if self.normalize_b_factor == 2:
                self.all_coloring_values_max, self.all_coloring_values_min = 0.0, 0.0 # We compute new extreme values, after normalization
                self.normalize_b_factor_according_to_displayed_residues(MISA, chain_name)


    ## Normalize b_factor according to the displayed residues and update the extreme numerical values for the B factor coloring value
    def normalize_b_factor_according_to_displayed_residues(self, MISA, chain_name):
        if self.verbose in [1, 3]:
            print('Normalizing B-factor with respect to the displayed residues')
        all_b_factor = [MISA.coloring_value[chain_name][new_res_index] for new_res_index in MISA.residue_mapping.old2new[chain_name].values() if isinstance(MISA.coloring_value[chain_name][new_res_index], numbers.Number)] # All the b_factor values (with control that the value is numerical, to avoid exception)
        if len(all_b_factor) > 1 :
            b_factor_mean, b_factor_std = np.mean(all_b_factor), np.std(all_b_factor)
            if b_factor_std > 0:
                for new_res_index in MISA.interface_string.i_string[chain_name].keys():
                    if new_res_index != 'italic' and isinstance(MISA.coloring_value[chain_name][new_res_index], numbers.Number):
                        MISA.coloring_value[chain_name][new_res_index] = ( MISA.coloring_value[chain_name][new_res_index] - b_factor_mean ) / b_factor_std
                        if MISA.coloring_value[chain_name][new_res_index] > self.all_coloring_values_max:
                            self.all_coloring_values_max = MISA.coloring_value[chain_name][new_res_index]
                        if MISA.coloring_value[chain_name][new_res_index] < self.all_coloring_values_min:
                            self.all_coloring_values_min = MISA.coloring_value[chain_name][new_res_index]

    ## @}

####################################################################
