from SBL import Multiple_interface_string_alignment as MISA 
from SBL import MISA_ColorEngines as mce
from weasyprint import HTML, CSS
from weasyprint.fonts import FontConfiguration
from collections import defaultdict
import math
import copy
import itertools


######################################################################
##\sbl_add_package_main_class{Multiple_interface_string_alignment, SBL::Colored_MISA::Colored_MCGP ,
##                            Store a MISA.MCGP and its associated color_engine to color it.
##                            Input parameters:
##                              - MCGP : instance of MISA.MISA_chainid_group_processor
##                              - color_engine : instance of mce.X_color_engine (with X one of the coloring methods : SSE, B_factor, BSA, Delta_ASA)
##                          }   
class Colored_MCGP: #   
    
    ## \name Initialize
    ## @{
    def __init__(self, MCGP, color_engine): # cMCGP = colored MCGP
        self.MCGP         = MCGP # MISA.MISA_chainid_group_processor
        self.color_engine = color_engine # mce.X_color_engine
    ## @}
        

#######################################################################
##\sbl_add_package_main_class{Multiple_interface_string_alignment, SBL::Colored_MISA::cMCGP_constructor ,
##                            Construct from each MISA.MISA_chainid_group_processor (MCGP) one colored MCGP (cMCGP) per color_engine (SSE, BSA, Delta_ASA, B_factor)
##                            Input parameters:
##                              - verbose : (int) verbosity level
##                              - all_MCGP : (list) all the MISA.MISA_chainid_group_processor
##                              - idir : (str) directory, containing intervor output files
##                              - vdir : (str) directory, containing vorlume output files
##                              - pdb_id2path : (dict) maps the pdbid to the corresponding file path (for example pdb_id2path['6lzg'] = '../data/6lzg.pdb')
##                              - normalize_b_factor : (int) the normalization to apply for the B-factor coloring
##                          }   
class cMCGP_constructor: # Construct from each MCGP one colored MCGP (cMCGP)
    
    ## \name Initialize the constructor, including the different color_engine_parsers
    ## @{
    def __init__(self, verbose, all_MCGP, idir, vdir, pdb_id2path, normalize_b_factor):
        self.verbose              = verbose
        self.all_MCGP             = all_MCGP #{MISA_chain_id : MCGP}
        
        if self.verbose in [1, 3]:
            print('Initializing Color Engine Parsers')
        # Initialize the different color engines parsers with their mandatory fields. Each of them contains the field self.coloring_value, containing the coloring value of every residue of every chain, as well as self.verbose, and eventual specific fields (as self.normalize_b_factor).
        self.SSE_parser                = mce.SSE_coloring_parser(verbose, pdb_id2path)
        self.BSA_parser                = mce.BSA_coloring_parser(verbose, idir)
        self.Delta_ASA_parser          = mce.Delta_ASA_coloring_parser(verbose, vdir)
        self.B_factor_parser           = mce.B_factor_coloring_parser(verbose, pdb_id2path, normalize_b_factor)
        #self.color_engine_parsers = [SSE_parser, BSA_parser, Delta_ASA_parser, B_factor_parser]
        self.all_cMCGP            = [] # To record the newly created colored MCGP
        
    ## @}
    ## \name Create the cMCGP and store them in the list all_cMCGP
    ## @{
    
    def run(self):
        if self.verbose in [1, 3]:
            print('Adding coloring')
        for MCGP in self.all_MCGP.values():
            # Initialize the cMCGP with each color_engine
            SSE_MCGP       = Colored_MCGP(copy.deepcopy(MCGP), mce.SSE_color_engine(self.SSE_parser))
            BSA_MCGP       = Colored_MCGP(copy.deepcopy(MCGP), mce.BSA_color_engine(self.BSA_parser))
            Delta_ASA_MCGP = Colored_MCGP(copy.deepcopy(MCGP), mce.Delta_ASA_color_engine(self.Delta_ASA_parser))
            B_factor_MCGP  = Colored_MCGP(copy.deepcopy(MCGP), mce.B_factor_color_engine(self.B_factor_parser))
            # Apply the coloring to the cMCGP
            for cMCGP in [SSE_MCGP, BSA_MCGP, Delta_ASA_MCGP, B_factor_MCGP]:
                cMCGP.color_engine.apply_coloring(cMCGP.MCGP) # add to each record a dictionary in the field record.color, which maps each resid to a color
                self.all_cMCGP.append(cMCGP) # Store it
        return self.all_cMCGP
                
        ## @}
        
#####################################################################
##\sbl_add_package_main_class{Multiple_interface_string_alignment, SBL::Colored_MISA::cMCGP_recorder ,
##                            Create the output files to record all the cMCGP.
##                            Input parameters:
##                              - verbose : (int) verbosity level
##                              - all_cMCGP : (list)
##                              - odir :(str) where to store the output files.
##                              - color_engine : instance of mce.X_color_engine (with X one of the coloring methods : SSE, B_factor, BSA, Delta_ASA)
##                          }  
class cMCGP_recorder: # Create the output files to record all the cMCGP
    def __init__(self, verbose, all_cMCGP, odir, bool_legend):
        self.verbose     = verbose
        self.all_cMCGP   = all_cMCGP # All the colored Misa Chain Id Group Processor
        self.odir        = odir # Output directory
        self.bool_legend = bool_legend # A boolean to decide if the legend is displayed

        
    ## Identify Chain_record_for_interface_string with identical display, and record them in cMCGP.equal_records as follows : {representant_record.name : [names, from, all, identical, records]}
    def gather_equal_records(self, cMCGP):
        cMCGP.equal_records = defaultdict(list) # if record1 == record2 == record3 : equal_records[record1_name] = [record2_name, record3_name]
        for pair in itertools.combinations(cMCGP.MCGP.all_records,2):
            # As self.all_records is ordered, and as itertools.combinations preserves the order
            # we don't need to construct an union-find structure, but just to take as representant_record the record pair[0]
            if pair[0].is_equal(pair[1]):
                cMCGP.equal_records[pair[0].name].append(pair[1].name)
                
    ## Translate the portion of i-string between index begin_idx and index end_idx in an html string
    def translated_sequence(self, record, begin_idx, end_idx):
        if self.verbose in [1,3]:
            print('translate sequence from %s to html string' % record.name)
        # Translate a portion of the sequence (defined by begin_idx and end_idx) to CSS format, with the appropriate color code.
        new_sequence = []
        for idx in range(begin_idx, end_idx):
            color = record.color[idx]
            if idx in record.diff_interface_res : 
                new_sequence.append('<i><span style="color: %s; -webkit-print-color-adjust: exact;">%s</span></i>' % (color,record.sequence[idx - record.min_id]))
            else:
                new_sequence.append('<span style="color: %s; -webkit-print-color-adjust: exact;">%s</span>' % (color,record.sequence[idx - record.min_id]))
        new_sequence.append('\n')
        return "".join(new_sequence)
    
    ## Create the header of the html, containing the legend and the color encoding
    def header_html(self, cMCGP):
        # bool_legend : (bool) if True, display the legend
        if self.verbose in [1,3]:
            print('create header html for %s' % cMCGP.MCGP.MISA_chain_id)
        # Create the header from the HTML file
        header = ['<!DOCTYPE html>\n<html lang = "en-US"> \n <head>\n <meta charset = "UTF-8">\n <style> \n']
        header.append('#resid {\n font-family: DejaVu Sans Mono;\n font-size: 10px\n; line-height: small\n}')
        header.append(' </style>\n </head>\n <body>\n <pre contenteditable="true" style="font-size: 11px; ">\n')
        header.append('<div style="width: 200px;  padding-top:10px; padding-bottom:10px;border: 1px solid #A0A0A0; text-align: center;background: #C0C0C0;">%s</div>' % cMCGP.MCGP.MISA_chain_id)
        legend = [] # Legend is a list of strings. 
        if self.bool_legend:
            legend.append('<i>Legend for the amino acids (aa) encoding :</i>\n \n For aa not at the interface :\n   <b>_</b>  if aa is missing\n   <b>-</b> if aa is present\n \n For aa at the interface :\n   <b>*</b>  if aa is missing\n   <b>X</b> if consensus aa (= most frequent among the bound structures, and in case of tie the first by alphabetical order)\n   <b>x</b>  otherwise \n   <i>(For bound structure files only) : </i>\n   <b><i>x</i></b> or <b><i>X</i></b>  if the aa is part of the consensus interface but not part of the interface of this file \n \n')     
            legend.append(cMCGP.color_engine.create_coloring_legend())
        header.append("".join(legend))
        ender  = '\n</pre>\n </body>\n</html>'
        return "".join(header), ender

    ## Adjust the spacing for the different Chain_record_for_interface_string.name , and call the different funtions necessary to create the output files 
    def create_output_files(self, cMCGP):
        self.gather_equal_records(cMCGP)
        # First compute some formating parameters (like spacing and record names)
        default_spacing = 15
        names = ["%s with res :%s" %(record.name, str(record.resolution)) for record in cMCGP.MCGP.all_records] + ['Residue Index']
        # Compute the spacing between chain name and sequence, in order to align all the sequences
        max_len_name = max([len(name) for name in names])
        dic_between_space = {}
        for name in names:
            len_spacing = default_spacing + max_len_name - len(name)
            dic_between_space[name] = "".join([" " for i in range(len_spacing)])
        # Length of each alignment is arbitrarily set to 60 aa per row
        len_align = 60

        # Then create the new pdf and html files
        self.generate_html_pdf(cMCGP, dic_between_space, len_align)

    
    ## Round up an integer to the nearest upper ten
    @staticmethod
    def roundupperten(x): 
        return x if x % 10 == 0 else x + 10 - x % 10


    ## Display a block of i-string alignment from a beginning index (begin_idx) up to an end index (end_idx)
    def create_block_sequences(self, cMCGP, dic_between_space, begin_idx, end_idx, display_names=True):
        if self.verbose in [1,3]:
            print('Create one block of sequences for %s between %s and %s' %(cMCGP.MCGP.MISA_chain_id, str(begin_idx), str(end_idx)))
        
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
        to_print_record_names = set(record_i.name for record_i in cMCGP.MCGP.all_records) - set([record_i for list_record in cMCGP.equal_records.values() for record_i in list_record])
        for record in cMCGP.MCGP.all_records:
            if record.name in to_print_record_names:
                if display_names:
                    record_print = "%s with res :%s" %(record.name, str(record.resolution))
                    html_string.append('<span id="resid">%s A%s</span>' %(record_print, dic_between_space[record_print]))
                html_string.append("<b>%s</b>\n" % self.translated_sequence(record, begin_idx, end_idx))
                if record.name in cMCGP.equal_records.keys():
                    if display_names:
                        html_string.append('<span id="resid">identical to : %s</span>\n' %(" - ".join(cMCGP.equal_records[record.name])))
                    else:
                        html_string.append(' \n')
            
        html_string.append("\n")

        return "".join(html_string)

    ## Create both html and pdf files
    def generate_html_pdf(self, cMCGP, dic_between_space, len_align):
        title = '%s-%s_string_alignment_interface_coloring_%s' % (cMCGP.MCGP.prefix, cMCGP.MCGP.MISA_chain_id, cMCGP.color_engine.coloring)
        header, ender = self.header_html(cMCGP)

        # Full length sequence in one time
        
        spacing_between_subwindow = "  " # The space between two concatenated subwindows
        html_string = [header]
        html_blocks = [] # ['line1', 'line2', ..., 'lineN'] To concatenate the corresponding lines together, before gluing all of them together
        for i,subwindow in enumerate(cMCGP.MCGP.window):
            
            if i == 0:
                new_html_string = self.create_block_sequences(cMCGP, dic_between_space, subwindow[0], subwindow[1]+1)
                # First iteration : we initialize html_blocks
                html_blocks = new_html_string.split('\n')
            else:
                display_names = False # As the different rows are concatenated, we don't want to have the name of each row for each subwindow. Thus, display_names = False.
                new_html_string = self.create_block_sequences(cMCGP, dic_between_space, subwindow[0], subwindow[1]+1, display_names)
                # We concatenate the corresponding lines together
                html_blocks = [html_blocks[i] + spacing_between_subwindow + new_html_string.split('\n')[i] for i in range(len(html_blocks))]
        html_string.append("\n".join(html_blocks)) # Each line from html_blocks is separated by '\n'
        html_string.append(ender)
        with open("%s/%s.html" % (self.odir, title), 'w') as html_file:
            html_file.write("".join(html_string))
        if self.verbose in [2, 3]:
            print("created %s/%s.html" % (self.odir, title))

        # Splitted sequence, for printing purpose
        html_string = [header]
        for subwindow in cMCGP.MCGP.window:
            begin_idx, end_idx = subwindow[0],min(subwindow[0] + len_align, subwindow[1]+1) # Portion of sequence currently translated
            for portion in range( math.ceil(((subwindow[1]+1)-subwindow[0]) / len_align) ):
                html_string.append(self.create_block_sequences(cMCGP, dic_between_space, begin_idx, end_idx))
                begin_idx += len_align
                end_idx    = min(end_idx + len_align, cMCGP.MCGP.extreme_indexes[1] + 1)
        html_string.append(ender)
        """
        # To get the same splitted display as the .pdf file, but in .html format
        with open("%s/%s-%s_splitted_string_alignment_interface.html" % (self.odir, cMCGP.MCGP.prefix, cMCGP.MCGP.MISA_chain_id), 'w') as html_file:
            html_file.write("".join(html_string))
        """

        font_config = FontConfiguration()
        html = HTML(string="".join(html_string))
        css = CSS(string='''
        @font-face {
            font-family: DejaVu Sans Mono;
        }
        pre { font-family: Gentium }''', font_config=font_config)
        html.write_pdf(
        "%s/%s.pdf" % (self.odir, title), stylesheets=[css],
        font_config=font_config)
        if self.verbose in [2, 3]:
            print("created %s/%s.pdf" % (self.odir, title))
    ## @}
     
    def run(self):
        for cMCGP in self.all_cMCGP:
            self.gather_equal_records(cMCGP)
            self.create_output_files(cMCGP)

             
        
    
        
