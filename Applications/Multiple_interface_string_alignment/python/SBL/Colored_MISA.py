from SBL import Multiple_interface_string_alignment as MISA 
from SBL import MISA_ColorEngines as mce
from weasyprint import HTML, CSS
from weasyprint.fonts import FontConfiguration
from collections import defaultdict
import math
import copy
import itertools
import os
import pdb
import pickle


######################################################################
##\sbl_add_package_main_class{Multiple_interface_string_alignment, SBL::Colored_MISA::Colored_MISA ,
##                            Store a MISA.MISA and its associated color_engine to color it.
##                            Input parameters:
##                              - MISA : instance of MISA.MISA
##                              - color_engine : instance of mce.X_color_engine (with X one of the coloring methods : SSE, B_factor, BSA, Delta_ASA)
##                          }   
class Colored_MISA: #   
    
    ## \name Initialization
    ## @{
    def __init__(self, MISA, color_engine): # cMISA = colored MISA
        self.MISA         = MISA # MISA.MISA
        self.color_engine = color_engine # mce.X_color_engine
    ## @}
        

#######################################################################
##\sbl_add_package_main_class{Multiple_interface_string_alignment, SBL::Colored_MISA::cMISA_constructor ,
##                            Construct from each MISA.MISA (MISA) one colored MISA (cMISA) per color_engine (SSE, BSA, Delta_ASA, B_factor)
##                            Input parameters:
##                              - verbose : (int) verbosity level
##                              - all_MISA : (list) all the MISA.MISA
##                              - idir : (str) directory, containing intervor output files
##                              - vdir : (str) directory, containing vorlume output files
##                              - odir : (str) directory, containing the MISA output
##                              - pdb_id2path : (dict) maps the pdbid to the corresponding file path (for example pdb_id2path['6lzg'] = '../data/6lzg.pdb')
##                              - normalize_b_factor : (int) the normalization to apply for the B-factor coloring
##                          }   
class cMISA_constructor: # Construct from each MISA one colored MISA (cMISA)
    
    ## \name Initialize the constructor, including the different color_engine_parsers
    ## @{
    def __init__(self, verbose, all_MISA, idir, vdir, odir, pdb_id2path, normalize_b_factor):
        self.verbose              = verbose
        self.all_MISA             = all_MISA #{MISA_id : MISA}
        self.odir                 = odir
        
        if self.verbose in [1, 3]:
            print('Initializing Color Engine Parsers')
        # Initialize the different color engines parsers with their mandatory fields. Each of them contains the field self.coloring_value, containing the coloring value of every residue of every chain, as well as self.verbose, and eventual specific fields (as self.normalize_b_factor).
        self.SSE_parser                = mce.SSE_coloring_parser(verbose, pdb_id2path)
        self.BSA_parser                = mce.BSA_coloring_parser(verbose, idir)
        self.Delta_ASA_parser          = mce.Delta_ASA_coloring_parser(verbose, vdir)
        self.B_factor_parser           = mce.B_factor_coloring_parser(verbose, pdb_id2path, normalize_b_factor)
        #self.color_engine_parsers = [SSE_parser, BSA_parser, Delta_ASA_parser, B_factor_parser]
        self.all_cMISA                 = [] # To record the newly created colored MISA
        
    ## @}
    ## \name Create the cMISA and store them in the list all_cMISA. Store the BSA for sbl-misa-diff.py
    ## @{
    
    ## Record the BSA of each cMISA.MISA.header[chain_name] in the MISA directory
    def record_BSA(self, BSA_MISA):
        for chain_name, chain_pdbid in BSA_MISA.MISA.header['pdbid'].items():
            with open(os.path.join("%s/raw-data" % self.odir, "%s-%s-bsa.txt" %(chain_pdbid, BSA_MISA.MISA.header['chain'][chain_name])), 'wb') as bsa_file:
                pickle.dump(BSA_MISA.MISA.coloring_value[chain_name], bsa_file)
    
    def run(self):
        if self.verbose in [1, 3]:
            print('Adding coloring')
        for MISA in self.all_MISA.values():
                    
            # Initialize the cMISA with each color_engine
            SSE_MISA       = Colored_MISA(copy.deepcopy(MISA), mce.SSE_color_engine(self.SSE_parser))
            BSA_MISA       = Colored_MISA(copy.deepcopy(MISA), mce.BSA_color_engine(self.BSA_parser))
            Delta_ASA_MISA = Colored_MISA(copy.deepcopy(MISA), mce.Delta_ASA_color_engine(self.Delta_ASA_parser))
            B_factor_MISA  = Colored_MISA(copy.deepcopy(MISA), mce.B_factor_color_engine(self.B_factor_parser))
            # Apply the coloring to the cMISA
            for cMISA in [SSE_MISA, BSA_MISA, Delta_ASA_MISA, B_factor_MISA]:
                cMISA.color_engine.apply_coloring(cMISA.MISA) # add to each cMISA.MISA.header[chain_name] a dictionary in the field cMISA.MISA.header[chain_name].color, which maps each new_res_index to a color
                self.all_cMISA.append(cMISA) # Store it
            self.record_BSA(BSA_MISA) # For sbl-misa-diff.py purpose
        return self.all_cMISA
                
        ## @}
        
#####################################################################
##\sbl_add_package_main_class{Multiple_interface_string_alignment, SBL::Colored_MISA::cMISA_cMISA.MISA.header[chain_name]er ,
##                            Create the output files to record all the cMISA.
##                            Input parameters:
##                              - verbose : (int) verbosity level
##                              - prefix : (str) prefix to append at the beginnig of the output files
##                              - all_cMISA : (list)
##                              - odir :(str) where to store the output files.
##                              - bool_legend : (bool) if True (default), the legend will be displayed.
##                          }  
class cMISA_recorder: # Create the output files to record all the cMISA
    
    ## \name Initialization and run
    ## @{
    def __init__(self, verbose, prefix, all_cMISA, odir, bool_legend):
        self.verbose         = verbose
        self.prefix          = prefix
        self.all_cMISA       = all_cMISA # All the colored Misa Chain Id Group Processor
        self.odir            = odir # Output directory for the all_coloring files
        self.subodir         = self.odir + "/single-coloring-figures"
        if not os.path.exists(self.subodir): os.system("mkdir %s" % self.subodir)
        self.bool_legend     = bool_legend # A boolean to decide if the legend is displayed
        self.all_coloring_displays = defaultdict(dict) # A dict, indexed by the MISA_id and containing a dict for each coloring, which is used to create the global .html file containing all the colorings for each MISA_id : self.all_coloring_displays['SARS-CoV-1-RBD'] = {'header' = 'header, 'ender' = ender, 'SSE_coloring' = SSE_coloring, ...} Each value of this sub-dictionary is a string.
    
    def run(self):
        for cMISA in self.all_cMISA:
            self.gather_equal_chain_by_cMISA(cMISA)
            self.create_single_coloring_output_files(cMISA)
        self.create_all_coloring_output_files()

    ## @}
    ## \name Helper methods
    ## @{
    
    ## Round up an index to the nearest upper ten index
    @staticmethod
    def roundupperten(x):
        return x if x % 10 == 0 else x + 10 - x % 10
    
    def get_ten_resid(self, cMISA, resid):
        if cMISA.MISA.need_MSA: # We display the indexing from the MSA
            ten_resid = self.roundupperten(resid)
        else: # We display the new indexing
            chain_name       = cMISA.MISA.header['name'][0] # All the chains have the same mapping
            old_index_resid = cMISA.MISA.residue_mapping.new2old[chain_name][resid]
            old_ten_resid   = (' ', self.roundupperten(old_index_resid[1]), ' ')
            try:
                ten_resid = cMISA.MISA.residue_mapping.old2new[chain_name][old_ten_resid]
            except:
                ten_resid = max(cMISA.MISA.residue_mapping.old2new[chain_name].values()) + 1 # If the upper ten resid doesn't exist, we return a upper bound for the resid value
        return ten_resid

            
    ## Identify Chain_cMISA.MISA.header[chain_name]_for_interface_string with identical display, and cMISA.MISA.header[chain_name] them in cMISA.equal_chains as follows : {representant_cMISA.MISA.header[chain_name].name : [names, from, all, identical, cMISA.MISA.header[chain_name]s]}
    def gather_equal_chain_by_cMISA(self, cMISA):
        cMISA.equal_chains = defaultdict(list) 
        all_chain_names = [chain_name for chain_name in cMISA.MISA.header['name']]
        for pair in itertools.combinations(all_chain_names,2):
            # As all chains is ordered, and as itertools.combinations preserves the order
            # we don't need to construct an union-find structure, but just to take as representant_chain the chain whose chain_name = pair[0]
            if cMISA.MISA.interface_string.is_equal(pair[0], pair[1]): # If they have the same representation
                cMISA.equal_chains[pair[0]].append(pair[1])
                
    ## Create a html file in self.odir from a title and a list of html strings
    def create_html(self, output_directory, title, html_list): 
        with open("%s/%s.html" % (output_directory, title), 'w') as html_file:
            html_file.write("".join(html_list))
        if self.verbose in [2, 3]:
            print("created %s/%s.html" % (output_directory, title))
                
    ## @}
    ## \name Create the output files
    ## @{
                
    ## Translate the portion of the i-string between indexes 'begin_resid' and 'end_resid' into an html string
    def translated_sequence(self, cMISA, chain_name, begin_resid, end_resid):
        if self.verbose in [1,3]:
            print('translate sequence from %s to html string' % chain_name)
        new_sequence = []
        for new_res_index in range(begin_resid, end_resid):
            try:
                new_sequence.append(cMISA.MISA.interface_string.i_string[chain_name][new_res_index])
            except:
                pdb.set_trace()
        new_sequence.append('\n')
        return "".join(new_sequence)
    
    ## Create the header of the html, containing the legend and the color encoding, if bool_legend
    def header_html(self, cMISA):
        # bool_legend : (bool) if True, display the generic legend
        if self.verbose in [1,3]:
            print('create header html for %s' % cMISA.MISA.header['MISA_id'])
            
        # Create the header from the HTML file
        header = ['<!-- header -->\n']
        header.append('<!DOCTYPE html>\n<html lang = "en-US"> \n <head>\n <meta charset = "UTF-8">\n <style> \n')
        header.append('#resid {\n font-family: DejaVu Sans Mono;\n font-size: 10px\n; line-height: small\n}')
        header.append(' </style>\n </head>\n <body>\n <pre contenteditable="true" style="font-size: 11px; ">\n')
        
        # Create the ender from the HTML file
        ender  = '\n<!-- ender -->\n</pre>\n </body>\n</html>'
        
        # Create the generic legend
        legend = ['<!-- legend -->\n'] # Legend is a list of strings. 
        legend.append('<i>Legend for the amino acids (aa) encoding :</i>\n \n For aa not at the interface :\n   <b>_</b>  if aa is missing\n   <b>-</b> if aa is present\n \n For aa at the interface :\n   <b>*</b>  if aa is missing\n   <b>X</b> if consensus aa (= most frequent among the bound structures, and in case of tie the first by alphabetical order)\n   <b>x</b>  otherwise \n   <i>(For bound structure files only) : </i>\n   <b><i>x</i></b> or <b><i>X</i></b>  if the aa is part of the consensus interface but not part of the interface of this file \n \n')   
        
        # Record the generic legend, as well as the header, the ender and the prefix (for the filename) for the all_coloring display. (They are in common for all the MISA_id)
        self.all_coloring_displays['prefix'] = self.prefix
        self.all_coloring_displays['header'] = "".join(header)
        self.all_coloring_displays['legend'][cMISA.MISA.header['MISA_id']] = "".join(legend)
        self.all_coloring_displays['ender']  = ender
        # Record the generic legend for the single coloring display, if bool_legend is True
        if self.bool_legend:
            header.append("".join(legend))

        # Create the coloring legend for the single coloring display
        color_legend_title = '<div style="width: 400px;  padding-top:10px; padding-bottom:10px;border: 1px solid #A0A0A0; text-align: center;background: #C0C0C0; -webkit-print-color-adjust: exact;">MISA %s for MISA-ID %s </div>' % (cMISA.color_engine.coloring, cMISA.MISA.header['MISA_id']) # Display the coloring and the MISA Chain ID in a grey frame
        color_legend = '<!-- %s-%s -->\n' % (cMISA.color_engine.coloring, cMISA.MISA.header['MISA_id']) + color_legend_title + cMISA.color_engine.create_coloring_legend() 
        
        # Record the coloring legend for the all_coloring_displays
        MISA_id = cMISA.MISA.header['MISA_id']
        self.all_coloring_displays[MISA_id][cMISA.color_engine.coloring] = [color_legend] 
        # Record the coloring legend for the single_coloring display (even if bool_legend == False)
        header.append(color_legend)
    
        header = "".join(header) # Convert the header into a single string
        return header, ender

    ## Adjust the spacing for the different Chain_cMISA.MISA.header[chain_name]_for_interface_string.name, and call the different functions necessary to create the output files 
    def create_single_coloring_output_files(self, cMISA):
        # First compute some formating parameters (like spacing and cMISA.MISA.header[chain_name] names)
        default_spacing = 15
        names = ["%s, res :%s Å, %s interf res" %(chain_name, str(cMISA.MISA.header['resolution'][chain_name]), str(len(cMISA.MISA.interface_oneside.I[chain_name].keys()))) for chain_name in cMISA.MISA.header['name']] + ['Residue Index']
        # Compute the spacing between chain name and sequence, in order to align all the sequences
        max_len_name = max([len(name) for name in names])
        dic_between_space = {}
        for name in names:
            len_spacing = default_spacing + max_len_name - len(name)
            dic_between_space[name] = "".join([" " for i in range(len_spacing)])
        # Length of each alignment is arbitrarily set to 60 aa per row
        len_align = 60

        # Then create the new pdf and html files
        self.generate_html_pdf(cMISA, dic_between_space, len_align)


    # Return the old index (str), eventually containing the insertion code, of the residue
    def get_old_index_str(self, cMISA, new_res_index):
        chain_name    = cMISA.MISA.header['name'][0] # This function is only used for the chains that don't need a MSA : they have all the same renumbering
        old_res_index = cMISA.MISA.residue_mapping.new2old[chain_name][new_res_index]
        if old_res_index[2] == ' ':
            return str(old_res_index[1])
        else:
            return str(old_res_index[1]) + old_res_index[2]
        
    ## Display a block of i-string alignment from a beginning index (begin_resid) up to an end index (end_resid)
    def create_block_sequences(self, cMISA, dic_between_space, begin_resid, end_resid, display_names=True):
        
        html_sequence = []
        # Display of the record sequences
        to_print_record_names = set(chain_name for chain_name in cMISA.MISA.header['name']) - set([chain_name for list_equal_chains in cMISA.equal_chains.values() for chain_name in list_equal_chains])
        for chain_name in cMISA.MISA.header['name']:
            if chain_name in to_print_record_names:
                if display_names:
                    record_print = "%s, res :%s Å, %s interf res" %(chain_name, str(cMISA.MISA.header['resolution'][chain_name]), str(len(cMISA.MISA.interface_oneside.I[chain_name])))
                    html_sequence.append('<span id="resid">%s%s  </span>' %(record_print, dic_between_space[record_print]))
                html_sequence.append("<b>%s</b>\n" % self.translated_sequence(cMISA, chain_name, begin_resid, end_resid))
                if chain_name in cMISA.equal_chains.keys():
                    if display_names:
                        html_sequence.append('<span id="resid">identical to : %s</span>\n' %(" - ".join(cMISA.equal_chains[chain_name])))
                    else:
                        html_sequence.append(' \n')            
        html_sequence.append("\n")

        html_index = []
        if cMISA.MISA.need_MSA:
            begin_resid_str = str(begin_resid)
            
        if not cMISA.MISA.need_MSA: # We display the original numbering
            begin_resid_str = self.get_old_index_str(cMISA, begin_resid)

        if self.verbose in [1,3]:
            print('Create one block of sequences for %s' % cMISA.MISA.header['MISA_id'])        
 
        # Display of the index
        index_list, marquer_list = [], [] # To indicate the index from 1 residue out of ten, and point him with a '|'
        if end_resid < begin_resid + len(begin_resid_str):
            sequence_str, marquer_str = "",""
        else:
            #ten_resid = self.roundupperten(begin_resid)
            ten_resid = self.get_ten_resid(cMISA, begin_resid)
            # From begin_resid to first ten
            if ten_resid - begin_resid >= len(begin_resid_str):
                n_dash              = ten_resid - begin_resid - len(begin_resid_str)
                index_partial_seq   = "".join([begin_resid_str] + ['-' for i in range(n_dash)])
                marquer_partial_seq = "".join(['|'] + [' ' for i in range(n_dash + len(begin_resid_str) - 1)])
            else:
                n_dash              = ten_resid - begin_resid
                index_partial_seq   = "".join(['-' for i in range(n_dash)])
                marquer_partial_seq = "".join([' ' for i in range(n_dash)])
            index_list.append('<span style="color: black; -webkit-print-color-adjust: exact;">%s</span>' %(index_partial_seq))
            marquer_list.append('<span style="color: black; -webkit-print-color-adjust: exact;">%s</span>' %(marquer_partial_seq))
            
            
            # Then from ten to ten
            if ten_resid < end_resid:
                for i in range(math.ceil((end_resid - ten_resid)/10)):
                    index_i             = ten_resid + i*10
                    if cMISA.MISA.need_MSA:
                        index_i_str     = str(index_i)
                    else:
                        index_i_str         = self.get_old_index_str(cMISA, index_i)
                    n_dash              = min(index_i + 10, end_resid) - index_i - len(index_i_str)
                    index_partial_seq   = "".join([index_i_str] + ['-' for i in range(n_dash)])
                    marquer_partial_seq = "".join(['|'] + [' ' for i in range(n_dash + len(index_i_str) - 1)])
                    index_list.append('<span style="color: black; -webkit-print-color-adjust: exact;">%s</span>' %(index_partial_seq))
                    marquer_list.append('<span style="color: black; -webkit-print-color-adjust: exact;">%s</span>' %(marquer_partial_seq))
            index_list.append('\n'), marquer_list.append('\n')
            sequence_str, marquer_str = "".join(index_list), "".join(marquer_list)
        if display_names:
            html_index.append('<span id="resid">%s%s  </span>' %('Residue Index', dic_between_space["Residue Index"]))
        html_index.append(sequence_str)
        if display_names:
            html_index.append('<span id="resid">%s%s</span>' %('               ', dic_between_space["Residue Index"])) # For correct alignment
        html_index.append(marquer_str)
        
        html_one_coloring = html_index + html_sequence
        return "".join(html_one_coloring)

    ## Create both html and pdf files : 
    def generate_html_pdf(self, cMISA, dic_between_space, len_align):

        # Full length sequence in one time
        spacing_between_subwindow = "  " # The space between two concatenated subwindows
        html_body = [] # ['line1', 'line2', ..., 'lineN'] To concatenate the corresponding lines together, before gluing all of them together
        for i,subwindow in enumerate(cMISA.MISA.header['windows']):
            if i == 0:
                new_html_string = self.create_block_sequences(cMISA, dic_between_space, subwindow[0], subwindow[1]+1)
                # First iteration : we initialize html_body
                html_body = new_html_string.split('\n')
            else:
                display_names = False # As the different rows are concatenated, we don't want to have the name of each row for each subwindow. Thus, display_names = False.
                new_html_string = self.create_block_sequences(cMISA, dic_between_space, subwindow[0], subwindow[1]+1, display_names)
                # We concatenate the corresponding lines together
                html_body = [html_body[i] + spacing_between_subwindow + new_html_string.split('\n')[i] for i in range(len(html_body))]
        html_body_string = "\n".join(html_body) # Each line from html_body is separated by '\n'
        
        # Record the colored MISA as a single coloring .html file
        MISA_id = cMISA.MISA.header['MISA_id']
        title = '%s-%s_string_alignment_interface_coloring_%s' % (self.prefix, MISA_id, cMISA.color_engine.coloring)
        header, ender = self.header_html(cMISA)
        html_one_coloring = [header] + [html_body_string] + [ender]
        self.create_html(self.subodir, title, html_one_coloring)
            
        # Record the html_body_string for the all_coloring display in self.all_coloring_displays
        self.all_coloring_displays[MISA_id][cMISA.color_engine.coloring].append(html_body_string) # self.all_coloring_displays[MISA_id][cMISA.color_engine.coloring] = [color_legend, html_body_string] 

        # Splitted sequence display, for printing purpose
        html_one_coloring = [header]
        for subwindow in cMISA.MISA.header['windows']:
            begin_resid, end_resid = subwindow[0],min(subwindow[0] + len_align, subwindow[1]+1) # Portion of sequence currently translated
            for portion in range( math.ceil(((subwindow[1]+1)-subwindow[0]) / len_align) ):
                html_one_coloring.append(self.create_block_sequences(cMISA, dic_between_space, begin_resid, end_resid))
                begin_resid += len_align
                end_resid    = min(end_resid + len_align, subwindow[1]+1)
        html_one_coloring.append(ender)
        
        """
        # To get the same splitted display as the .pdf file, but in .html format
        with open("%s/%s-%s_splitted_string_alignment_interface.html" % (self.odir, self.prefix, cMISA.MISA.header['MISA_id']), 'w') as html_file:
            html_file.write("".join(html_one_coloring))
        """

        font_config = FontConfiguration()
        html = HTML(string="".join(html_one_coloring))
        css = CSS(string='''
        @font-face {
            font-family: DejaVu Sans Mono;
        }
        pre { font-family: Gentium }''', font_config=font_config)
        html.write_pdf(
        "%s/%s.pdf" % (self.subodir, title), stylesheets=[css],
        font_config=font_config)
        if self.verbose in [2, 3]:
            print("created %s/%s.pdf" % (self.odir, title))
    ## @}
    
    ## Create one big file per MISA_id containing all the different colorings for this MISA_id
    def create_all_coloring_output_files(self):
        # The different MISA_id are all the keys of the dictionary self.all_coloring_displays apart from 'prefix', 'header', 'legend' and 'ender'
        all_MISA_ids = [key for key in list(self.all_coloring_displays.keys()) if key not in ['prefix', 'header', 'legend', 'ender']]
        for MISA_id in all_MISA_ids:
            html_all_coloring = [self.all_coloring_displays['header'],self.all_coloring_displays['legend'][MISA_id]] # A list to cMISA.MISA.header[chain_name] in the right order the different substrings from the all_coloring file.
            colorings = list(self.all_coloring_displays[MISA_id].keys()) # Every different coloring method
            for coloring in colorings:
                html_all_coloring.append("\n".join(self.all_coloring_displays[MISA_id][coloring])) # self.all_coloring_displays[MISA_id][coloring] = [color_legend, html_body_string]
            html_all_coloring.append(self.all_coloring_displays['ender'])
            title = "%s-%s" % (MISA_id, self.all_coloring_displays['prefix'])
            self.create_html(self.odir, title, html_all_coloring)

             
        
    
        
