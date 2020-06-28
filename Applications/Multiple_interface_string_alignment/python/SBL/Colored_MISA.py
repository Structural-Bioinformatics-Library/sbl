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
##\sbl_add_package_main_class{Multiple_interface_string_alignment, SBL::Colored_MISA::Colored_MIGP ,
##                            Store a MISA.MIGP and its associated color_engine to color it.
##                            Input parameters:
##                              - MIGP : instance of MISA.MISA_id_group_processor
##                              - color_engine : instance of mce.X_color_engine (with X one of the coloring methods : SSE, B_factor, BSA, Delta_ASA)
##                          }   
class Colored_MIGP: #   
    
    ## \name Initialization
    ## @{
    def __init__(self, MIGP, color_engine): # cMIGP = colored MIGP
        self.MIGP         = MIGP # MISA.MISA_id_group_processor
        self.color_engine = color_engine # mce.X_color_engine
    ## @}
        

#######################################################################
##\sbl_add_package_main_class{Multiple_interface_string_alignment, SBL::Colored_MISA::cMIGP_constructor ,
##                            Construct from each MISA.MISA_id_group_processor (MIGP) one colored MIGP (cMIGP) per color_engine (SSE, BSA, Delta_ASA, B_factor)
##                            Input parameters:
##                              - verbose : (int) verbosity level
##                              - all_MIGP : (list) all the MISA.MISA_id_group_processor
##                              - idir : (str) directory, containing intervor output files
##                              - vdir : (str) directory, containing vorlume output files
##                              - odir : (str) directory, containing the MISA output
##                              - pdb_id2path : (dict) maps the pdbid to the corresponding file path (for example pdb_id2path['6lzg'] = '../data/6lzg.pdb')
##                              - normalize_b_factor : (int) the normalization to apply for the B-factor coloring
##                          }   
class cMIGP_constructor: # Construct from each MIGP one colored MIGP (cMIGP)
    
    ## \name Initialize the constructor, including the different color_engine_parsers
    ## @{
    def __init__(self, verbose, all_MIGP, idir, vdir, odir, pdb_id2path, normalize_b_factor):
        self.verbose              = verbose
        self.all_MIGP             = all_MIGP #{MISA_id : MIGP}
        self.odir                 = odir
        
        if self.verbose in [1, 3]:
            print('Initializing Color Engine Parsers')
        # Initialize the different color engines parsers with their mandatory fields. Each of them contains the field self.coloring_value, containing the coloring value of every residue of every chain, as well as self.verbose, and eventual specific fields (as self.normalize_b_factor).
        self.SSE_parser                = mce.SSE_coloring_parser(verbose, pdb_id2path)
        self.BSA_parser                = mce.BSA_coloring_parser(verbose, idir)
        self.Delta_ASA_parser          = mce.Delta_ASA_coloring_parser(verbose, vdir)
        self.B_factor_parser           = mce.B_factor_coloring_parser(verbose, pdb_id2path, normalize_b_factor)
        #self.color_engine_parsers = [SSE_parser, BSA_parser, Delta_ASA_parser, B_factor_parser]
        self.all_cMIGP            = [] # To record the newly created colored MIGP
        
    ## @}
    ## \name Create the cMIGP and store them in the list all_cMIGP. Store the BSA for sbl-misa-diff.py
    ## @{
    
    ## Record the BSA of each record in the MISA directory
    def record_BSA(self, BSA_MIGP):
        for record in BSA_MIGP.MIGP.all_records:
            with open(os.path.join("%s/raw-data" % self.odir, "%s-%s-%s-bsa.txt" %(record.MISA_id, record.pdbid, record.chain)), 'wb') as bsa_file:
                pickle.dump(record.coloring_value, bsa_file)
    
    def run(self):
        if self.verbose in [1, 3]:
            print('Adding coloring')
        for MIGP in self.all_MIGP.values():
                    
            # Initialize the cMIGP with each color_engine
            SSE_MIGP       = Colored_MIGP(copy.deepcopy(MIGP), mce.SSE_color_engine(self.SSE_parser))
            BSA_MIGP       = Colored_MIGP(copy.deepcopy(MIGP), mce.BSA_color_engine(self.BSA_parser))
            Delta_ASA_MIGP = Colored_MIGP(copy.deepcopy(MIGP), mce.Delta_ASA_color_engine(self.Delta_ASA_parser))
            B_factor_MIGP  = Colored_MIGP(copy.deepcopy(MIGP), mce.B_factor_color_engine(self.B_factor_parser))
            # Apply the coloring to the cMIGP
            for cMIGP in [SSE_MIGP, BSA_MIGP, Delta_ASA_MIGP, B_factor_MIGP]:
                cMIGP.color_engine.apply_coloring(cMIGP.MIGP) # add to each record a dictionary in the field record.color, which maps each resid to a color
                self.all_cMIGP.append(cMIGP) # Store it
            self.record_BSA(BSA_MIGP) # For sbl-misa-diff.py purpose
        return self.all_cMIGP
                
        ## @}
        
#####################################################################
##\sbl_add_package_main_class{Multiple_interface_string_alignment, SBL::Colored_MISA::cMIGP_recorder ,
##                            Create the output files to record all the cMIGP.
##                            Input parameters:
##                              - verbose : (int) verbosity level
##                              - prefix : (str) prefix to append at the beginnig of the output files
##                              - all_cMIGP : (list)
##                              - odir :(str) where to store the output files.
##                              - bool_legend : (bool) if True (default), the legend will be displayed.
##                          }  
class cMIGP_recorder: # Create the output files to record all the cMIGP
    
    ## \name Initialization and run
    ## @{
    def __init__(self, verbose, prefix, all_cMIGP, odir, bool_legend):
        self.verbose         = verbose
        self.prefix          = prefix
        self.all_cMIGP       = all_cMIGP # All the colored Misa Chain Id Group Processor
        self.odir            = odir # Output directory for the all_coloring files
        self.subodir         = self.odir + "/single-coloring-figures"
        if not os.path.exists(self.subodir): os.system("mkdir %s" % self.subodir)
        self.bool_legend     = bool_legend # A boolean to decide if the legend is displayed
        self.all_coloring_displays = defaultdict(dict) # A dict, indexed by the MISA_id and containing a dict for each coloring, which is used to create the global .html file containing all the colorings for each MISA_id : self.all_coloring_displays['SARS-CoV-1-RBD'] = {'header' = 'header, 'ender' = ender, 'SSE_coloring' = SSE_coloring, ...} Each value of this sub-dictionary is a string.
    
    def run(self):
        for cMIGP in self.all_cMIGP:
            self.gather_equal_records(cMIGP)
            self.create_single_coloring_output_files(cMIGP)
        self.create_all_coloring_output_files()

    ## @}
    ## \name Helper methods
    ## @{
    
    ## Round up an integer to the nearest upper ten
    @staticmethod
    def roundupperten(x): 
        return x if x % 10 == 0 else x + 10 - x % 10
        
    ## Identify Chain_record_for_interface_string with identical display, and record them in cMIGP.equal_records as follows : {representant_record.name : [names, from, all, identical, records]}
    def gather_equal_records(self, cMIGP):
        cMIGP.equal_records = defaultdict(list) # if record1 == record2 == record3 : equal_records[record1_name] = [record2_name, record3_name]
        for pair in itertools.combinations(cMIGP.MIGP.all_records,2):
            # As self.all_records is ordered, and as itertools.combinations preserves the order
            # we don't need to construct an union-find structure, but just to take as representant_record the record pair[0]
            if pair[0].is_equal(pair[1]):
                cMIGP.equal_records[pair[0].name].append(pair[1].name)
                
    ## Create a html file in self.odir from a title and a list of html strings
    def create_html(self, output_directory, title, html_list): 
        with open("%s/%s.html" % (output_directory, title), 'w') as html_file:
            html_file.write("".join(html_list))
        if self.verbose in [2, 3]:
            print("created %s/%s.html" % (output_directory, title))
                
    ## @}
    ## \name Create the output files
    ## @{
                
    ## Translate the portion of the i-string of the Chain_record 'record' between indexes 'begin_idx' and 'end_idx' into an html string
    def translated_sequence(self, record, begin_idx, end_idx):
        if self.verbose in [1,3]:
            print('translate sequence from %s to html string' % record.name)
        # Translate a portion of the sequence (defined by begin_idx and end_idx) to CSS format, with the appropriate color code.
        new_sequence = []
        for idx in range(begin_idx, end_idx):
            color = record.color[idx]
            if idx in record.diff_interface_res or not record.bound: 
                new_sequence.append('<i><span style="color: %s; -webkit-print-color-adjust: exact;">%s</span></i>' % (color,record.sequence[idx - record.min_id]))
            else:
                new_sequence.append('<span style="color: %s; -webkit-print-color-adjust: exact;">%s</span>' % (color,record.sequence[idx - record.min_id]))
        new_sequence.append('\n')
        return "".join(new_sequence)
    
    ## Create the header of the html, containing the legend and the color encoding, if bool_legend
    def header_html(self, cMIGP):
        # bool_legend : (bool) if True, display the generic legend
        if self.verbose in [1,3]:
            print('create header html for %s' % cMIGP.MIGP.MISA_id)
            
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
        self.all_coloring_displays['legend'][cMIGP.MIGP.MISA_id] = "".join(legend)
        self.all_coloring_displays['ender']  = ender
        # Record the generic legend for the single coloring display, if bool_legend is True
        if self.bool_legend:
            header.append("".join(legend))

        # Create the coloring legend for the single coloring display
        color_legend_title = '<div style="width: 350px;  padding-top:10px; padding-bottom:10px;border: 1px solid #A0A0A0; text-align: center;background: #C0C0C0; -webkit-print-color-adjust: exact;">MISA/%s : %s </div>' % (cMIGP.color_engine.coloring, cMIGP.MIGP.MISA_id) # Display the coloring and the MISA Chain ID in a grey frame
        color_legend = '<!-- %s-%s -->\n' % (cMIGP.color_engine.coloring, cMIGP.MIGP.MISA_id) + color_legend_title + cMIGP.color_engine.create_coloring_legend() 
        
        # Record the coloring legend for the all_coloring_displays
        MISA_id = cMIGP.MIGP.MISA_id
        self.all_coloring_displays[MISA_id][cMIGP.color_engine.coloring] = [color_legend] 
        # Record the coloring legend for the single_coloring display (even if bool_legend == False)
        header.append(color_legend)
    
        header = "".join(header) # Convert the header into a single string
        return header, ender

    ## Adjust the spacing for the different Chain_record_for_interface_string.name, and call the different functions necessary to create the output files 
    def create_single_coloring_output_files(self, cMIGP):
        # First compute some formating parameters (like spacing and record names)
        default_spacing = 15
        names = ["%s, res :%s Å, %s interf res" %(record.name, str(record.resolution), str(len(record.res_interface_index))) for record in cMIGP.MIGP.all_records] + ['Residue Index']
        # Compute the spacing between chain name and sequence, in order to align all the sequences
        max_len_name = max([len(name) for name in names])
        dic_between_space = {}
        for name in names:
            len_spacing = default_spacing + max_len_name - len(name)
            dic_between_space[name] = "".join([" " for i in range(len_spacing)])
        # Length of each alignment is arbitrarily set to 60 aa per row
        len_align = 60

        # Then create the new pdf and html files
        self.generate_html_pdf(cMIGP, dic_between_space, len_align)


    ## Display a block of i-string alignment from a beginning index (begin_idx) up to an end index (end_idx)
    def create_block_sequences(self, cMIGP, dic_between_space, begin_idx, end_idx, display_names=True):
        if self.verbose in [1,3]:
            print('Create one block of sequences for %s between %s and %s' %(cMIGP.MIGP.MISA_id, str(begin_idx), str(end_idx)))
        
        # display_names (bool) : if True (default), the first column of each row, containing the name, is displayed.
        html_one_coloring = []
        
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
            html_one_coloring.append('<span id="resid">%s%s  </span>' %('Residue Index', dic_between_space["Residue Index"]))
        html_one_coloring.append(sequence_str)
        if display_names:
            html_one_coloring.append('<span id="resid">%s%s</span>' %('               ', dic_between_space["Residue Index"])) # For correct alignment
        html_one_coloring.append(marquer_str)

        # Display of the record sequences
        to_print_record_names = set(record_i.name for record_i in cMIGP.MIGP.all_records) - set([record_i for list_record in cMIGP.equal_records.values() for record_i in list_record])
        for record in cMIGP.MIGP.all_records:
            if record.name in to_print_record_names:
                if display_names:
                    record_print = "%s, res :%s Å, %s interf res" %(record.name, str(record.resolution), str(len(record.res_interface_index)))
                    html_one_coloring.append('<span id="resid">%s%s  </span>' %(record_print, dic_between_space[record_print]))
                html_one_coloring.append("<b>%s</b>\n" % self.translated_sequence(record, begin_idx, end_idx))
                if record.name in cMIGP.equal_records.keys():
                    if display_names:
                        html_one_coloring.append('<span id="resid">identical to : %s</span>\n' %(" - ".join(cMIGP.equal_records[record.name])))
                    else:
                        html_one_coloring.append(' \n')
            
        html_one_coloring.append("\n")

        return "".join(html_one_coloring)

    ## Create both html and pdf files : 
    def generate_html_pdf(self, cMIGP, dic_between_space, len_align):

        # Full length sequence in one time
        spacing_between_subwindow = "  " # The space between two concatenated subwindows
        html_body = [] # ['line1', 'line2', ..., 'lineN'] To concatenate the corresponding lines together, before gluing all of them together
        for i,subwindow in enumerate(cMIGP.MIGP.window):
            
            if i == 0:
                new_html_string = self.create_block_sequences(cMIGP, dic_between_space, subwindow[0], subwindow[1]+1)
                # First iteration : we initialize html_body
                html_body = new_html_string.split('\n')
            else:
                display_names = False # As the different rows are concatenated, we don't want to have the name of each row for each subwindow. Thus, display_names = False.
                new_html_string = self.create_block_sequences(cMIGP, dic_between_space, subwindow[0], subwindow[1]+1, display_names)
                # We concatenate the corresponding lines together
                html_body = [html_body[i] + spacing_between_subwindow + new_html_string.split('\n')[i] for i in range(len(html_body))]
        html_body_string = "\n".join(html_body) # Each line from html_body is separated by '\n'
        
        # Record the colored MIGP as a single coloring .html file
        
        title = '%s-%s_string_alignment_interface_coloring_%s' % (self.prefix, cMIGP.MIGP.MISA_id, cMIGP.color_engine.coloring)
        header, ender = self.header_html(cMIGP)
        html_one_coloring = [header] + [html_body_string] + [ender]
        self.create_html(self.subodir, title, html_one_coloring)
            
        # Record the html_body_string for the all_coloring display in self.all_coloring_displays
        MISA_id = cMIGP.MIGP.MISA_id
        self.all_coloring_displays[MISA_id][cMIGP.color_engine.coloring].append(html_body_string) # self.all_coloring_displays[MISA_id][cMIGP.color_engine.coloring] = [color_legend, html_body_string] 

        # Splitted sequence display, for printing purpose
        html_one_coloring = [header]
        for subwindow in cMIGP.MIGP.window:
            begin_idx, end_idx = subwindow[0],min(subwindow[0] + len_align, subwindow[1]+1) # Portion of sequence currently translated
            for portion in range( math.ceil(((subwindow[1]+1)-subwindow[0]) / len_align) ):
                html_one_coloring.append(self.create_block_sequences(cMIGP, dic_between_space, begin_idx, end_idx))
                begin_idx += len_align
                end_idx    = min(end_idx + len_align, cMIGP.MIGP.extreme_indexes[1] + 1)
        html_one_coloring.append(ender)
        
        """
        # To get the same splitted display as the .pdf file, but in .html format
        with open("%s/%s-%s_splitted_string_alignment_interface.html" % (self.odir, self.prefix, cMIGP.MIGP.MISA_id), 'w') as html_file:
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
            html_all_coloring = [self.all_coloring_displays['header'],self.all_coloring_displays['legend'][MISA_id]] # A list to record in the right order the different substrings from the all_coloring file.
            colorings = list(self.all_coloring_displays[MISA_id].keys()) # Every different coloring method
            for coloring in colorings:
                html_all_coloring.append("\n".join(self.all_coloring_displays[MISA_id][coloring])) # self.all_coloring_displays[MISA_id][coloring] = [color_legend, html_body_string]
            html_all_coloring.append(self.all_coloring_displays['ender'])
            title = "%s-%s" % (MISA_id, self.all_coloring_displays['prefix'])
            self.create_html(self.odir, title, html_all_coloring)

             
        
    
        
