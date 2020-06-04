from Bio.PDB.DSSP import dssp_dict_from_pdb_file
import Bio
from Bio.PDB import Polypeptide, PDBParser, Selection
import numbers
from collections import defaultdict
import matplotlib.pyplot as plt
import matplotlib as mpl
from matplotlib.colors import ListedColormap
import base64
from io import BytesIO
import numpy as np
from PALSE import *

####################################################################
"""
This program contains the Color Engines. Each coloring X (for X in : SSE, BSA, Delta_ASA, B_factor) is composed from 2 classes :
- X_coloring_parser, which computes the value of the quantity X in every residue from every chain from every MCGP, and record it in self.coloring_value.
self.coloring_value is a dictionnary organized as follows : {pdbid : {chain_name : {resid:X_value},...} ,...}
- X_coloring , which is the color engine of a single MCGP, initizalized with coloring_value. It will ensure the translation of a value from X to a color, as well as the legend.
"""
####################################################################

# Helper class, for the coloring with continuous value (as BSA, B-Factor or Delta_ASA), for the display of a colorbar
class ColorbarTools:
    
    ## Darken the colormap so it's more readable
    @staticmethod
    def darken_colorbar(cmap, darkness_parameter):
        cmap = cmap(np.arange(cmap.N))
        cmap[:,0:3] *= darkness_parameter 
        cmap = ListedColormap(cmap)
        return cmap
    
    
    ## Convert a Matplotlib colorbar into an HTML fig
    @staticmethod
    def create_colorbar_img(cmap, colorbar_min_extremity, colorbar_max_extremity):
        # Create a Matplotlib fig
        fig, ax = plt.subplots(figsize=(3, 0.5))
        fig.subplots_adjust(bottom=0.5)            
        norm = mpl.colors.Normalize(vmin=colorbar_min_extremity, vmax=colorbar_max_extremity)
        cb1 = mpl.colorbar.ColorbarBase(ax, cmap=cmap,norm=norm,orientation='horizontal')
        
        # Record it as a temporary figure, to convert it to html
        tmpfile = BytesIO()
        fig.savefig(tmpfile, format='png')
        encoded = base64.b64encode(tmpfile.getvalue()).decode('utf-8')
        return '<img src=\'data:image/png;base64,{}\'>'.format(encoded)
    
    
    ## Return a string containing the coloring legend (colorbar + associated legend)
    @staticmethod
    def colorbar_legend(coloring, colorbar_parameters):
        # colorbar_parameters contains a list of tuples. Each of them correspond to one color bar, and is organized as follows :
        # (cmap, colorbar_min_extremity, colorbar_max_extremity, associated_legend)
        coloring_legend = []        
        coloring_legend.append('<i>Color scheme for the %s :</i> \n' % coloring)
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
    
####################################################################
class SSE_coloring_parser:
    def __init__(self, verbose, pdb_id2path):
        self.verbose     = verbose
        self.pdb_id2path = pdb_id2path # Dic : pdb_id2path['6lzg'] = '../data/pdb-data/6lzg.pdb'
        self.extract_coloring_data_for_all_residues() # Create the dic self.coloring_value
        
    ## Extract the secondary structure for each residue and return a Python dictionary.
    def extract_coloring_data_for_all_residues(self):
        if self.verbose in [1, 3]:
            print('extracting SSE coloring')
        self.coloring_value = defaultdict(dict) # {pdbid : {chain_name : {resid:sse_value},...} ,...}
        p = PDBParser()
        for pdbid, pdbfile in self.pdb_id2path.items():
            dssp_dict = dssp_dict_from_pdb_file(pdbfile)[0] # dssp_dict[('A',(' ', 1, ' '))] = ('F', '-', 86, -121.2, 127.9, 1546, -2, -0.3, -84, -0.1, -119, -0.2, -2, -0.0) : contains all the information on the sse in DSSP format
            structure = p.get_structure('X', pdbfile)
            model = structure[0]
            for chain in model:
                chain_name = chain.get_id() # 'A'
                self.coloring_value[pdbid][chain_name] = {}
                for residue in chain.get_residues():
                    self.extract_secondary_structure_residue(dssp_dict, pdbid, chain_name,residue)
    
    
    ## Extract the secondary structure for each residue from the PDB file, in the DSSP convention and record it in the dictionary containing the SSE values for each residue
    def extract_secondary_structure_residue(self, dssp_dict, pdbid, chain_name, residue):
        try : # If the residue is present 
            self.coloring_value[pdbid][chain_name][residue.get_id()[1]] = dssp_dict[(chain_name, (' ',residue.get_id()[1],' '))][1] if dssp_dict[(chain_name, (' ',residue.get_id()[1],' '))][1] != '-' else 'O' # In case of '-' character for Other, we replace it by 'O'
        except: # If the residue is missing
            self.coloring_value[pdbid][chain_name][residue.get_id()[1]] = 'N' # residue.get_id() = (' ',resid,' ')
            
####################################################################
class SSE_coloring:
    
    ## Default constructor
    def __init__(self, coloring_parser):
        self.verbose     = coloring_parser.verbose
        self.coloring    = 'SSE'
        # The SSE are recorded with letters : these two dictionaries record the correspondence with the meaning, and with the associated color.
        self.sse2meaning = {'H' : '4-turn helix', 'B' : 'Isolated beta-bridge residue', 'E' : 'Extended strand', 'G' : '3-turn helix', 'I' : '5-turn helix', 'T' : 'Hydrogen bonded turn', 'S' : 'Bend', 'O' : 'Other', 'N' : 'Missing Residue'}
        self.sse2color      = {'G' : '#E88E04', 'H' : '#E84904', 'I' : '#E80704', 'B' : '#0476E8', 'E' : '#0E04E8', 'S' : '#8CD102','T' : '#029335',  'O' : '#633604',  'N' : '#636563'}
        self.coloring_value = coloring_parser.coloring_value # A dictionary
    
    
    def apply_coloring(self, MCGP):
        self.extract_coloring_value_MCGP(MCGP) # Create a map coloring_value for each record, contains the restriction of self.coloring_value to the residues of this record
        self.convert_coloring_value_to_color(MCGP) # Create a map color, converting the coloring value into a color
    
    def extract_coloring_value_MCGP(self, MCGP):
        for record in MCGP.all_records:
            self.add_coloring_to_record(record) 
 
    ## Extract and store the SSE value for each residue. The residue without coloring information receive the 'N' tag, for None
    def add_coloring_to_record(self, record):
        if self.verbose in [1,3]:
            print('extract %s coloring for %s' % (self.coloring, record.name))
        record.coloring_value = {} # coloring[resid] = coloring_value
        for resid in record.present_res_names.keys():
            try: # If the residue has a sse value
                record.coloring_value[resid] = self.coloring_value[record.pdbid][record.chain][resid]
            except: # If there is a missing sse value
                record.coloring_value[resid] = 'N' # For None
        for resid in record.missing_res:
            record.coloring_value[resid] = 'N'
    
    def convert_coloring_value_to_color(self, MCGP):
        for record in MCGP.all_records:
            record.color = {}
            for resid in record.present_res_names.keys():
                record.color[resid] = self.color_letter(record.coloring_value[resid])
            for resid in record.missing_res:
                record.color[resid] = self.color_letter(record.coloring_value[resid])

    
    ## Return a string containing the legend corresponding to SSE coloring
    def create_coloring_legend(self):
        coloring_legend = []
        coloring_legend.append('\n<i>Color scheme for %s :</i>' % self.coloring)
        n_items_by_row = 5 # Number of legend items by row
        for i,(key,val) in enumerate(self.sse2color.items()):
            #header.append('#%s { \ncolor: %s;\n font-family: DejaVu Sans Mono; \n;font-size: 10px\n; line-height: small\n   } \n' % (key,val))
            if i % n_items_by_row == 0:
                coloring_legend.append('\n')
            coloring_legend.append('<span style="color: %s; -webkit-print-color-adjust: exact;">%s</span>  -  ' % (val,self.sse2meaning[key]))
        coloring_legend.append('\n\n')
        return "".join(coloring_legend)
    
    
    ## Return the hexadecimal color of a letter according to it's secondary structure value
    def color_letter(self, sse_value):
        return self.sse2color[sse_value]

####################################################################    
class BSA_coloring_parser:

    def __init__(self, verbose, idir):
        self.verbose = verbose
        self.idir    = idir # Directory containing the intervor files
        self.extract_coloring_data_for_all_residues() # Create the dic self.coloring_value
        
    ## Parse the filename from the output files produced by intervor, located in self.idir, and extract the buried surface area (bsa)
    def extract_coloring_data_for_all_residues(self):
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
                                print("Total buried surface area for chain %s from file %s is %s " %(chain, pdbid, str(total_bsa)))
                                
####################################################################    
class BSA_coloring:

    ## Default constructor
    def __init__(self, coloring_parser):
        self.verbose        = coloring_parser.verbose
        self.coloring       = 'BSA'
        self.coloring_value = coloring_parser.coloring_value
        self.max_bsa        = 0.0
        self.min_bsa        = 0.0
        
        
    def apply_coloring(self, MCGP):
        self.extract_coloring_value_MCGP(MCGP) # Create a map coloring_value for each record, contains the restriction of self.coloring_value to the residues of this record
        self.initialize_cmap()
        self.convert_coloring_value_to_color(MCGP) # Create a map color, converting the coloring value into a color
        
        
   ## Gather the necessary information for the coloring of each Chain_record_for_interface_string
    def extract_coloring_value_MCGP(self, MCGP):
        for record in MCGP.all_records:
            self.add_coloring_to_record(record)
                
    
    ## Extract and store the coloring value for each residue. The residue without coloring information receive the 'N' tag, for None. Returns the extreme (numerical) values for the coloring information.
    def add_coloring_to_record(self, record):
        # self.coloring_value = {pdbid : {chain_name : {resid:coloring_value},...} ,...}
        if self.verbose in [1,3]:
            print('extract %s coloring for %s' % (self.coloring, record.name))
        record.coloring_value = {} # coloring[resid] = coloring_value
        for resid in record.present_res_names.keys():
            try: # If the residue has a coloring value
                record.coloring_value[resid] = self.coloring_value[record.pdbid][record.chain][resid]
                print('BSA',record.coloring_value[resid])
                if isinstance(record.coloring_value[resid], numbers.Number): # Assert the bsa is numerical, to avoid exception
                    if record.coloring_value[resid] > self.max_bsa:
                        self.max_bsa = record.coloring_value[resid]
                    if record.coloring_value[resid] < self.min_bsa:
                        self.min_bsa = record.coloring_value[resid]
            except: # If there is a missing coloring value
                record.coloring_value[resid] = 'N' # For None
        for resid in record.missing_res:
            record.coloring_value[resid] = 'N'
            
            
    def convert_coloring_value_to_color(self, MCGP):
        for record in MCGP.all_records:
            record.color = {}
            for resid in record.present_res_names.keys():
                record.color[resid] = self.color_letter(record.coloring_value[resid])
            for resid in record.missing_res:
                record.color[resid] = self.color_letter(record.coloring_value[resid])
    
    def initialize_cmap(self):
        darkness_parameter = 0.8
        self.cmap          = ColorbarTools.darken_colorbar(mpl.cm.autumn.reversed(), darkness_parameter)
    
    ## Return a string containing the coloring associated to the BSA
    def create_coloring_legend(self):
        # Then create a tuple containing the data for the coloring legend : (cmap, colorbar_min_extremity, colorbar_max_extremity, associated_legend)
        colorbar_min_extremity    = self.min_bsa
        colorbar_max_extremity    = self.max_bsa
        cmap_legend               = 'Buried Surface Area (BSA) (in A^2)'
        colorbar_parameters_tuple = (self.cmap, colorbar_min_extremity, colorbar_max_extremity, cmap_legend)
        coloring_legend           = ColorbarTools.colorbar_legend(self.coloring, [colorbar_parameters_tuple]) # Argument is a list of tuples
        return coloring_legend
    
    
    ## Return the hexadecimal color of a letter according to it's bsa value
    def color_letter(self, bsa_value):
        if bsa_value == 'N': # If the coloring value is unknown, we display it in dimgrey
            color = mpl.colors.to_hex('dimgrey')
        else: 
            if self.max_bsa > self.min_bsa: # Regular case
                color = mpl.colors.to_hex(self.cmap((bsa_value - self.min_bsa) / (self.max_bsa - self.min_bsa)))
            else: # Degenerate case
                color = mpl.colors.to_hex(self.cmap(self.min_bsa))
        return color

####################################################################
class Delta_ASA_coloring_parser:
    
    def __init__(self, verbose, vdir):
        self.verbose = verbose
        self.vdir    = vdir # Directory containing vorlume output files
        self.extract_coloring_data_for_all_residues() # Create the dictionnary self.coloring_value
        
    ## Parse the filename from the output files produced by sbl-vorlume, located in self.vdir, to extract the accessible surface area (asa)
    def extract_coloring_data_for_all_residues(self):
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
                            
####################################################################
class Delta_ASA_coloring:
    
    ## Default constructor
    def __init__(self, coloring_parser):
        self.verbose        = coloring_parser.verbose
        self.coloring       = 'Delta_ASA'
        self.coloring_value = coloring_parser.coloring_value
        self.min_asa        = 0.0
        self.max_asa        = 0.0
        self.min_delta_asa  = 0.0
        self.max_delta_asa  = 0.0
        self.mean_asa       = {} 
        
    def apply_coloring(self, MCGP):
        self.extract_coloring_value_MCGP(MCGP) # Create a map coloring_value for each record, contains the restriction of self.coloring_value to the residues of this record
        self.initialize_cmap()
        self.convert_coloring_value_to_color(MCGP) # Create a map color, converting the coloring value into a color
    
    ## Gather the necessary data for the coloring of each Chain_record_for_interface_string
    def extract_coloring_value_MCGP(self, MCGP):
        for record in MCGP.all_records:
            self.add_coloring_to_record(record) 
        self.compute_mean_asa(MCGP) 
        self.compute_delta_asa(MCGP)
                
        #valid_mean = self.compute_mean_asa(MCGP) # valid_mean is a bool that record if a mean accessible surface area has been computed
        #if valid_mean:
            #min_delta_asa, max_delta_asa = self.compute_delta_asa()
        #else: # If the computing of the mean accessible surface area was impossible, we use ASA instead of Delta ASA
            #self.coloring = 'asa'

        #Initialization of the coloring tool for the MISA chain group processor
        #self.color_tool = Coloring_tools(self.coloring, self.min_col_val, self.max_col_val, min_delta_asa, max_delta_asa)  


    ## Extract and store the asa value for each residue. The residue without asa information receive the 'N' tag, for None.
    def add_coloring_to_record(self, record):
        if self.verbose in [1,3]:
            print('extract %s coloring for %s' % (self.coloring, record.name))
        record.coloring_value = {} # coloring[resid] = coloring_value
        for resid in record.present_res_names.keys():
            try: # If the residue has a ASA value
                record.coloring_value[resid] = self.coloring_value[record.pdbid][record.chain][resid]
                # If the coloring value is numerical (for example not the sse coloring)
                if isinstance(self.coloring_value[resid], numbers.Number):
                    if record.coloring_value[resid] > self.max_asa:
                        self.max_asa = record.coloring_value[resid]
                    if record.coloring_value[resid] < self.min_asa:
                        self.min_asa = record.coloring_value[resid]
            except: # If there is a missing coloring value
                record.coloring_value[resid] = 'N' # For None
        for resid in record.missing_res:
            record.coloring_value[resid] = 'N'
    
    ## Compute the mean accessible surface area among the different unbound structures, if they do exist
    def compute_mean_asa(self, MCGP):
        dic_all_asa = defaultdict(list) # {resid:[asa1,...]}
        dic_mean_asa = {}
        for record in MCGP.all_records:
            if not record.bound: # If the structure is unbound
                for resid, asa in record.coloring_value.items():
                    if asa != 'N': # If asa different from None
                        dic_all_asa[resid].append(asa)
        #if len(list(dic_all_asa.keys())) < 1:
                #self.coloring == 'asa'
                #print('You asked for a coloring delta_asa for %s, but you did not provide unbound files, necessary to compute the difference between the accessible surface area in bound structures vs. in unbound structures. The coloring will thus be ASA, and not Delta_ASA' % record.MISA_chain_id)
                #return False
        for resid in dic_all_asa.keys():
            dic_mean_asa[resid] = sum(dic_all_asa[resid])/len(dic_all_asa[resid])
        self.mean_asa = dic_mean_asa


    ## Compute the difference between the mean accessible surface area for each resid of each record and the actual accessible surface area value
    def compute_delta_asa(self, MCGP):
        # Record the extreme values for delta_asa
        for record in MCGP.all_records:
            if record.bound: # We compute delta_asa only for the bound structures
                for resid, asa in record.coloring_value.items():
                    if asa != 'N': # If asa different from None
                        try: # if self.mean_asa[resid] exists
                            record.coloring_value[resid] = asa - self.mean_asa[resid]
                            
                            if record.coloring_value[resid] < self.min_delta_asa:
                                self.min_delta_asa = record.coloring_value[resid]
                            elif record.coloring_value[resid] > self.max_delta_asa:
                                self.max_delta_asa = record.coloring_value[resid]
                        except: # The residue didn't exist among the unbound structures <=> self.mean_asa[resid] did not exist
                            record.coloring_value[resid] = 'B'
    
        
    def convert_coloring_value_to_color(self, MCGP):
        for record in MCGP.all_records:
            record.color = {}
            for resid in record.present_res_names.keys():
                record.color[resid] = self.color_letter(record.coloring_value[resid], record.bound)
            for resid in record.missing_res:
                record.color[resid] = self.color_letter(record.coloring_value[resid], record.bound)
        
    #def get_extreme_values(min_asa, max_asa, min_delta_asa, max_delta_asa):
        #Extreme ASA (Accessible Surface Area) values
        #self.min_asa = min_asa
        #self.max_asa = max_asa
        #Extreme Delta ASA values
        #self.min_delta_asa = min_delta_asa
        #self.max_delta_asa = max_delta_asa
        #min_delta_asa, max_delta_asa = 0.0, 0.0 # Extreme values for delta_asa : will only be used if coloring == delta_asa
        #valid_mean = self.compute_mean_asa() # valid_mean is a bool that record if a mean accessible surface area has been computed
        #if valid_mean:
            #min_delta_asa, max_delta_asa = self.compute_delta_asa()
        #else: # If the computing of the mean accessible surface area was impossible, we use ASA instead of DELTA ASA
            #self.coloring = 'asa'

    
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
        cmap_d_asa_legend               = 'Bound structures : <span style="color: %s; -webkit-print-color-adjust: exact;">In light grey residues in bound structure for which miss corresponding ASA values in the unbound structures</span>\n Per residue i, delta_ASA = ASA[i] - mean(ASA[i]) (mean is computed using the unbound structures) (in A^2)\n' % mpl.colors.to_hex('darkgrey')
        colorbar_d_asa_parameters_tuple = (self.cmap_d_asa, colorbar_d_asa_min_extremity, colorbar_d_asa_max_extremity, cmap_d_asa_legend)
        
        # Second the coloring associated to ASA (unbound structures)
        # Create the associated tuple for displaying the legend: (cmap, colorbar_min_extremity, colorbar_max_extremity, associated_legend)
        colorbar_asa_min_extremity      = self.min_asa
        colorbar_asa_max_extremity      = self.max_asa
        cmap_asa_legend                 = 'Unbound structures : Accessible Surface Area (ASA) (in A^2)'
        colorbar_asa_parameters_tuple   = (self.cmap_asa, colorbar_asa_min_extremity, colorbar_asa_max_extremity, cmap_asa_legend)
        
        # Third, create the legend
        colorbar_parameters_tuple_list  = [colorbar_d_asa_parameters_tuple, colorbar_asa_parameters_tuple]
        coloring_legend                 = ColorbarTools.colorbar_legend(self.coloring, colorbar_parameters_tuple_list) 
        return coloring_legend

    
    ## Return the hexadecimal color of a letter according to it's coloring value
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
    
####################################################################
class B_factor_coloring_parser:
    
    def __init__(self, verbose, pdb_id2path, normalize_b_factor):
        self.verbose            = verbose
        self.pdb_id2path        = pdb_id2path
        self.normalize_b_factor = normalize_b_factor
        self.extract_coloring_data_for_all_residues()
        
    ## Extract the mean B-Factor per residue from PDB files, and convert it to isotropic B-factor in case of ANISOU (By taking the average of the eigenvalues). Eventually normalize it (if normalization_b_factor == 1). 
    def extract_coloring_data_for_all_residues(self):
        if self.verbose in [1, 3]:
            print('extracting B-factor coloring')
        self.coloring_value = defaultdict(dict) # {pdbid : {chain_name : {resid:b_factor},...} ,...}
        p = PDBParser()
        for pdbid, pdbfile in self.pdb_id2path.items():
            structure = p.get_structure('X', pdbfile)
            model = structure[0]
            for chain in model:
                chain_name = chain.get_id() # 'A'
                self.coloring_value[pdbid][chain_name] = {}
                all_b_factor_chain = [] # Record all the b_factor from a chain, to then standardize it (in term of mean and variance)
                for residue in chain.get_residues():
                    b_factor_res = self.extract_b_factor_residue(pdbid, chain_name, residue)
                    if isinstance(b_factor_res, numbers.Number):
                        all_b_factor_chain.append(b_factor_res)

                if self.normalize_b_factor == 1 and len(all_b_factor_chain) > 0: # standardization
                    b_factor_mean, b_factor_std = np.mean(all_b_factor_chain), np.std(all_b_factor_chain)
                    for residue in chain.get_residues():
                        self.coloring_value[pdbid][chain_name][residue.get_id()[1]] = (self.coloring_value[pdbid][chain_name][residue.get_id()[1]] - b_factor_mean) / b_factor_std
                        
    
    ## Extract the b_factor for one residue and record it in the dictionary containing the b_factor values for each residue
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
    
####################################################################
class B_factor_coloring:
    
    ## Default constructor
    def __init__(self, coloring_parser):
        self.verbose            = coloring_parser.verbose
        self.coloring           = 'B_factor'
        self.coloring_value     = coloring_parser.coloring_value
        self.normalize_b_factor = coloring_parser.normalize_b_factor
        self.min_bfactor        = 0.0
        self.max_bfactor        = 0.0
        
        
    def apply_coloring(self, MCGP):
        self.extract_coloring_value_MCGP(MCGP) # Create a map coloring_value for each record, contains the restriction of self.coloring_value to the residues of this record
        self.initialize_cmap()
        self.convert_coloring_value_to_color(MCGP) # Create a map color, converting the coloring value into a color
        
        
   ## Gather the necessary information for the coloring of each Chain_record_for_interface_string
    def extract_coloring_value_MCGP(self,MCGP):
        for record in MCGP.all_records:
            self.add_coloring_to_record(record) 


    ## Extract and store the coloring value for each residue. The residue without coloring information receive the 'N' tag, for None. Returns the extreme (numerical) values for the coloring information.
    def add_coloring_to_record(self, record):
        # self.coloring_value = {pdbid : {chain_name : {resid:coloring_value},...} ,...}
        if self.verbose in [1,3]:
            print('extract %s coloring for %s' % (self.coloring, record.name))
        record.coloring_value = {} # record.coloring_value[resid] = coloring_value
        for resid in record.present_res_names.keys():
            total_b_factor = [] # A list to record all the b factors
            try: # If the residue has a coloring value
                record.coloring_value[resid] = self.coloring_value[record.pdbid][record.chain][resid]
                if isinstance(record.coloring_value[resid], numbers.Number): # It should always be the case
                    if record.coloring_value[resid] > self.max_bfactor:
                        self.max_bfactor = record.coloring_value[resid]
                    if record.coloring_value[resid] < self.min_bfactor:
                        self.min_bfactor = record.coloring_value[resid]
            except: # If there is a missing coloring value
                record.coloring_value[resid] = 'N' # For None
        for resid in record.missing_res:
            record.coloring_value[resid] = 'N'
        if self.normalize_b_factor == 2:
            self.normalize_b_factor_according_to_displayed_residues(record)
    
    
    ## Normalize b_factor according to the displayed residues (if normalize_b_factor == 2) and update the extreme numerical values for the b_factor coloring value
    def normalize_b_factor_according_to_displayed_residues(self, record):
        if self.verbose in [1, 3]:
            print('Normalizing B-factor with respect to the displayed residues')
        all_b_factor = [record.coloring_value[resid] for resid in record.present_res_names.keys() if isinstance(record.coloring_value[resid], numbers.Number)] # All the b_factor values (with control that the value is numerical, to avoid exception)
        if len(all_b_factor) > 1:
            self.max_bfactor, self.min_bfactor = 0.0, 0.0 # We compute new extreme values
            b_factor_mean, b_factor_std = np.mean(all_b_factor), np.std(all_b_factor)
            for resid in record.present_res_names.keys():
                if isinstance(record.coloring_value[resid], numbers.Number):
                    if b_factor_std > 0:
                        record.coloring_value[resid] = ( record.coloring_value[resid] - b_factor_mean ) / b_factor_std
                        if record.coloring_value[resid] > self.max_bfactor:
                            self.max_bfactor = record.coloring_value[resid]
                        if record.coloring_value[resid] < self.min_bfactor:
                            self.min_bfactor = record.coloring_value[resid]
    
    
    def convert_coloring_value_to_color(self, MCGP):
        for record in MCGP.all_records:
            record.color = {}
            for resid in record.present_res_names.keys():
                record.color[resid] = self.color_letter(record.coloring_value[resid])
            for resid in record.missing_res:
                record.color[resid] = self.color_letter(record.coloring_value[resid])
    
    def initialize_cmap(self):
        darkness_parameter = 0.8
        self.cmap          = ColorbarTools.darken_colorbar(mpl.cm.autumn.reversed(), darkness_parameter)

    ## Return a string containing the coloring associated to the B-factor
    def create_coloring_legend(self):
        # create a tuple containing the data for the coloring legend : (cmap, colorbar_min_extremity, colorbar_max_extremity, associated_legend)
        colorbar_min_extremity    = self.min_bfactor
        colorbar_max_extremity    = self.max_bfactor
        cmap_legend               = 'B-Factor (in A^2)'
        colorbar_parameters_tuple = (self.cmap, colorbar_min_extremity, colorbar_max_extremity, cmap_legend)
        coloring_legend           = ColorbarTools.colorbar_legend(self.coloring, [colorbar_parameters_tuple]) # Argument is a list of tuples
        return coloring_legend
    
    
    ## Return the hexadecimal color of a letter according to it's b-factor value
    def color_letter(self, color_value):       
        if color_value == 'N': # If the coloring value is unknown, we display it in dimgrey
            color = mpl.colors.to_hex('dimgrey')
        else:            
            if self.max_bfactor > self.min_bfactor:
                color = mpl.colors.to_hex(self.cmap((color_value - self.min_bfactor) / (self.max_bfactor - self.min_bfactor)))
            else:
                color = mpl.colors.to_hex(self.cmap(self.min_bfactor))
        return color

    

        
 
