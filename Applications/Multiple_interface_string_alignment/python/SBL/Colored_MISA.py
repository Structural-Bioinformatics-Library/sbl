from SBL import Multiple_interface_string_alignment as MISA
from SBL import MISA_ColorEngines as mce
from weasyprint import HTML, CSS
from weasyprint.text.fonts import FontConfiguration
from collections import defaultdict
import math
import copy
import itertools
import os
import pdb
import pickle


def _hyphen_join(*parts):
    return "-".join(part for part in parts if part)


######################################################################
##\sbl_add_package_main_class{Multiple_interface_string_alignment, SBL::Multiple_interface_string_alignment::Colored_MISA,
##                            Store a MISA and its associated ColorEngine.,
##                            Only a container.
##                       }

class Colored_MISA:
#                            Store a MISA.MISA and its associated color_engine to color it.,
#                            Input parameters:
#                              - MISA : instance of MISA.MISA
#                              - color_engine : instance of mce.X_color_engine (with X one of the coloring  methods : SSE\, B_factor\, BSA\, Delta_ASA)

    ## \name Constructions
    ## @{
    
    ## Default constructor
    def __init__(self, MISA, color_engine): # cMISA = colored MISA
        self.MISA         = MISA # MISA.MISA
        self.color_engine = color_engine # mce.X_color_engine
    ## @}


#######################################################################
# Construct from each MISA.MISA (MISA) one colored MISA (cMISA) per color_engine (SSE, BSA, Delta_ASA, B_factor)
# Input parameters:
#                              - verbose : (int) verbosity level
#                              - all_MISA : (list) all the MISA.MISA
#                              - idir : (str) directory, containing intervor output files
#                              - vdir : (str) directory, containing vorlume output files
#                              - odir : (str) directory, containing the MISA output
#                              - pdb_id2path : (dict) maps the pdbid to the corresponding file path (for example pdb_id2path['6lzg'] = '../data/6lzg.pdb')
#                              - normalize_b_factor : (int) the normalization to apply for the B-factor coloring

##\sbl_add_package_main_class{Multiple_interface_string_alignment, SBL::Multiple_interface_string_alignment::cMISA_constructor ,
##                            Construct all the colored MISA (cMISA).,
##                            Construct from each MISA one colored MISA (cMISA) per ColorEngine (SSE\, BSA\, Delta ASA\, B factor).
##                       }

class cMISA_constructor: # Construct from each MISA one colored MISA (cMISA)

    ## \name Constructions
    ## @{
    
    ## Initialize with the MISA and the several ColorEngine Parser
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

    # Create the cMISA store them and record the BSA

    ## Record the BSA of each chain in the odir directory
    def record_BSA(self, BSA_MISA):
        for chain_name, chain_pdbid in BSA_MISA.MISA.header['pdbid'].items():
            chain_label = "%s-%s" %(chain_pdbid, BSA_MISA.MISA.header['chain'][chain_name])
            raw_data_dir = "%s/raw-data" % self.odir
            with open(os.path.join(raw_data_dir, "%s-bsa.pkl" % chain_label), 'wb') as bsa_file:
                pickle.dump(BSA_MISA.MISA.coloring_value[chain_name], bsa_file)
            with open(os.path.join(raw_data_dir, "%s-bsa.txt" % chain_label), 'w') as bsa_file:
                bsa_file.write("%s\n" % chain_label)
                for resid, bsa in sorted(BSA_MISA.MISA.coloring_value[chain_name].items(), key=lambda item: MISA.residue_sort_key(item[0])):
                    bsa_file.write("%s\t%s\n" %(MISA.residue_id_to_string(resid), bsa))
    
    
    ## Create the colored MISA and apply the coloring to each of them 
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
#                            Create the output files to record all the cMISA.
#                            Input parameters:
#                              - verbose : (int) verbosity level
#                              - prefix : (str) prefix to append at the beginnig of the output files
#                              - all_cMISA : (list)
#                              - odir :(str) where to store the output files.
#                              - bool_legend : (bool) if True (default), the legend will be displayed.


##\sbl_add_package_main_class{Multiple_interface_string_alignment, SBL::Multiple_interface_string_alignment::cMISA_recorder ,
##                            Record all the colored MISA.,
##                            Create the different output files and associated figures to record the MISA.
##                       }


class cMISA_recorder: # Create the output files to record all the cMISA

    ## \name Constructions
    ## @{
    
    ## Default constructor
    def __init__(self, verbose, prefix, all_cMISA, odir, bool_legend, xrange_length=None):
        self.verbose         = verbose
        self.prefix          = prefix
        self.all_cMISA       = all_cMISA # All the colored Misa Chain Id Group Processor
        self.odir            = odir # Output directory for the all_coloring files
        self.subodir         = self.odir + "/single-coloring-figures"
        if not os.path.exists(self.subodir): os.system("mkdir %s" % self.subodir)
        self.bool_legend     = bool_legend # A boolean to decide if the legend is displayed
        self.xrange_length   = xrange_length # Minimum interface-free run length omitted from plots
        self.all_coloring_displays = defaultdict(dict) # A dict, indexed by the MISA_id and containing a dict for each coloring, which is used to create the global .html file containing all the colorings for each MISA_id : self.all_coloring_displays['SARS-CoV-1-RBD'] = {'header' = 'header, 'ender' = ender, 'SSE_coloring' = SSE_coloring, ...} Each value of this sub-dictionary is a string.
    
    
    ## Create a html file in the odir directory from a title and a list of html Istrings
    def create_html(self, output_directory, title, html_list):
        with open("%s/%s.html" % (output_directory, title), 'w') as html_file:
            html_file.write("".join(html_list))
        if self.verbose in [2, 3]:
            print("created %s/%s.html" % (output_directory, title))


    ## Translate the portion of the I string between indexes beginresid and endresid into an html string
    def translated_sequence(self, cMISA, chain_name, begin_resid, end_resid):
        if self.verbose in [1,3]:
            print('translate sequence from %s to html string' % chain_name)
        new_sequence = []
        for resid in cMISA.MISA.residue_mapping.new_resids:
            if resid >= begin_resid and resid < end_resid:
                try:
                    new_sequence.append(cMISA.MISA.interface_string.i_string[chain_name][resid])
                except:
                    pdb.set_trace()
        new_sequence.append('\n')
        return "".join(new_sequence)


    ## Create the header of the html containing the legend and the color encoding 
    def header_html(self, cMISA):
        # bool_legend : (bool) if True, display the generic legend
        if self.verbose in [1,3]:
            print('create header html for %s' % cMISA.MISA.header['MISA_id'])

        # Create the header from the HTML file
        header = ['<!-- header -->\n']
        header.append('<!DOCTYPE html>\n<html lang = "en-US"> \n <head>\n <meta charset = "UTF-8">\n <style> \n')
        header.append('body, body *, pre, pre * {\n font-family: Menlo, Monaco, "DejaVu Sans Mono", "Courier New", monospace !important;\n font-size: 10px;\n line-height: 1.2;\n font-variant-ligatures: none;\n}\npre, pre * {\n white-space: pre;\n}\n.misa-interface-present {\n text-decoration: underline;\n text-decoration-color: #222222;\n text-decoration-thickness: 1.5px;\n text-underline-offset: 2px;\n}')
        header.append(' </style>\n </head>\n <body>\n <pre contenteditable="true">\n')

        # Create the ender from the HTML file
        ender  = '\n<!-- ender -->\n</pre>\n </body>\n</html>'

        # Create the generic legend
        legend = ['<!-- legend -->\n'] # Legend is a list of strings.
        legend.append('<i>Legend for the amino acids (aa) encoding :</i>\n \n For aa not at the interface :\n   <b>_</b>  if aa is missing\n   <b>-</b> if aa is present\n \n For aa at a consensus interface position :\n   <b>*</b>  if aa is missing\n   <b>X</b> if consensus aa (= most frequent among the bound structures, and in case of tie the first by alphabetical order)\n   <b>x</b>  otherwise \n   <i>(For bound structure files only) : </i>\n   <span class="misa-interface-present"><b>x</b></span> or <span class="misa-interface-present"><b>X</b></span>  if the aa is part of the interface of this file \n   <b><i>x</i></b> or <b><i>X</i></b>  if the aa is part of the consensus interface but not part of the interface of this file \n \n')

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


    ## Adjust the spacing for the different chain names and call the different functions necessary to create the output files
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


    ## Display a block of Istring alignment from a beginning index up to an end index
    def create_block_sequences(self, cMISA, dic_between_space, begin_resid, end_resid, display_names=True):
        end_resid = (' ', end_resid[1] + 1, ' ')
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
        if self.verbose in [1,3]:
            print('Create one block of sequences for %s' % cMISA.MISA.header['MISA_id'])
        sequence_str, marquer_str = self.create_index_rows(cMISA, begin_resid, end_resid)
        if display_names:
            html_index.append('<span id="resid">%s%s  </span>' %('Residue Index', dic_between_space["Residue Index"]))
        html_index.append(sequence_str)
        if display_names:
            html_index.append('<span id="resid">%s%s</span>' %('               ', dic_between_space["Residue Index"])) # For correct alignment
        html_index.append(marquer_str)

        html_one_coloring = html_index + html_sequence
        return "".join(html_one_coloring)

    ## Create both html and pdf files
    def generate_html_pdf(self, cMISA, dic_between_space, len_align):
        display_windows = MISA.compact_display_windows(
            cMISA.MISA.header['windows'],
            cMISA.MISA.residue_mapping.new_resids,
            set(cMISA.MISA.interface_pool.P),
            self.xrange_length,
        )

        # Full length sequence in one time
        spacing_between_subwindow = "  " # The space between two concatenated subwindows
        html_body = [] # ['line1', 'line2', ..., 'lineN'] To concatenate the corresponding lines together, before gluing all of them together
        for i,subwindow in enumerate(display_windows):
            if i == 0:
                new_html_string = self.create_block_sequences(cMISA, dic_between_space, subwindow[0], subwindow[1])
                # First iteration : we initialize html_body
                html_body = new_html_string.split('\n')
            else:
                display_names = False # As the different rows are concatenated, we don't want to have the name of each row for each subwindow. Thus, display_names = False.
                new_html_string = self.create_block_sequences(cMISA, dic_between_space, subwindow[0], subwindow[1], display_names)
                # We concatenate the corresponding lines together
                html_body = [html_body[i] + spacing_between_subwindow + new_html_string.split('\n')[i] for i in range(len(html_body))]
        html_body_string = "\n".join(html_body) # Each line from html_body is separated by '\n'

        # Record the colored MISA as a single coloring .html file
        MISA_id = cMISA.MISA.header['MISA_id']
        title = '%s_string_alignment_interface_coloring_%s' % (_hyphen_join(self.prefix, MISA_id), cMISA.color_engine.coloring)
        header, ender = self.header_html(cMISA)
        html_one_coloring = [header] + [html_body_string] + [ender]
        self.create_html(self.subodir, title, html_one_coloring)

        # Record the html_body_string for the all_coloring display in self.all_coloring_displays
        self.all_coloring_displays[MISA_id][cMISA.color_engine.coloring].append(html_body_string) # self.all_coloring_displays[MISA_id][cMISA.color_engine.coloring] = [color_legend, html_body_string]

        # Splitted sequence display, for printing purpose
        html_one_coloring = [header]
        for subwindow in display_windows:
            begin_resid, end_resid = subwindow[0],min((' ', subwindow[0][1] + len_align, ' '), subwindow[1]) # Portion of sequence currently translated
            for portion in range( math.ceil((subwindow[1][1] + 1 -subwindow[0][1]) / len_align) ):
                html_one_coloring.append(self.create_block_sequences(cMISA, dic_between_space, begin_resid, end_resid))
                begin_resid  = (' ', begin_resid[1] + len_align, ' ')
                end_resid    = min((' ', end_resid[1] + len_align, ' '), (' ', subwindow[1][1], ' '))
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
        body, body *, pre, pre * {
            font-family: Menlo, Monaco, "DejaVu Sans Mono", "Courier New", monospace !important;
            font-size: 10px;
            line-height: 1.2;
            font-variant-ligatures: none;
        }
        pre, pre * {
            white-space: pre;
        }
        .misa-interface-present {
            text-decoration: underline;
            text-decoration-color: #222222;
            text-decoration-thickness: 1.5px;
            text-underline-offset: 2px;
        }''', font_config=font_config)
        html.write_pdf(
        "%s/%s.pdf" % (self.subodir, title), stylesheets=[css],
        font_config=font_config)
        if self.verbose in [2, 3]:
            print("created %s/%s.pdf" % (self.odir, title))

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
            title = _hyphen_join(MISA_id, self.all_coloring_displays['prefix'])
            self.create_html(self.odir, title, html_all_coloring)
    
    ## Gather the chains with the same representation to lighten the display and create all the output files
    def run(self):
        for cMISA in self.all_cMISA:
            self.gather_equal_chain_by_cMISA(cMISA)
            self.create_single_coloring_output_files(cMISA)
        self.create_all_coloring_output_files()

    ## @}
    ## \name Internal Methods
    ## @{

    ## Round up an index to the nearest upper ten index
    @staticmethod
    def roundupperten(x):
        return x if x % 10 == 0 else x + 10 - x % 10

    
    ## Return the residue index rounded to the nearest upper ten index
    def get_ten_resid(self, cMISA, resid):
        ten_resid = (' ', self.roundupperten(resid[1]), ' ')
        return ten_resid


    ## Identify the chains with identical display and associate to each group thus constituted a representant chain
    # They are recorded in cMISA.equal_chains as follows : {representant_chain_name : [names, from, all, identical, chains]}
    def gather_equal_chain_by_cMISA(self, cMISA):
        cMISA.equal_chains = defaultdict(list)
        all_chain_names = [chain_name for chain_name in cMISA.MISA.header['name']]
        for pair in itertools.combinations(all_chain_names,2):
            # As all chains is ordered, and as itertools.combinations preserves the order
            # we don't need to construct an union-find structure, but just to take as representant_chain the chain whose chain_name = pair[0]
            if cMISA.MISA.interface_string.is_equal(pair[0], pair[1]): # If they have the same representation
                cMISA.equal_chains[pair[0]].append(pair[1])


    ## Return the index in string mode
    def get_index_str(self, cMISA, res_index):
        if res_index[2] == ' ':
            return str(res_index[1])
        else:
            return str(res_index[1]) + res_index[2]


    ## Create the two rows showing residue indexes and their tick markers
    def create_index_rows(self, cMISA, begin_resid, end_resid):
        displayed_resids = [
            resid
            for resid in cMISA.MISA.residue_mapping.new_resids
            if resid >= begin_resid and resid < end_resid
        ]
        if not displayed_resids:
            return "", ""

        index_chars = ['-'] * len(displayed_resids)
        marker_chars = [' '] * len(displayed_resids)
        ticks = [begin_resid]
        ten_resid = self.get_ten_resid(cMISA, begin_resid)
        while ten_resid < end_resid:
            ticks.append(ten_resid)
            ten_resid = (' ', ten_resid[1] + 10, ' ')

        last_label_end = -2
        for tick in ticks:
            tick_pos = self.get_number_of_resids_between(cMISA, begin_resid, tick)
            if tick_pos >= len(index_chars):
                continue
            index_str = self.get_index_str(cMISA, tick)
            label_end = tick_pos + len(index_str)
            if tick_pos <= last_label_end + 1 or label_end > len(index_chars):
                continue
            marker_chars[tick_pos] = '|'
            index_chars[tick_pos:label_end] = list(index_str)
            last_label_end = label_end - 1

        style = 'color: black; -webkit-print-color-adjust: exact;'
        sequence_str = '<span style="%s">%s</span>\n' %(style, "".join(index_chars))
        marquer_str = '<span style="%s">%s</span>\n' %(style, "".join(marker_chars))
        return sequence_str, marquer_str
    

    ## Return the number of resids included between a pair of indexes
    def get_number_of_resids_between(self, cMISA, begin_resid, end_resid):
        # Include begin_resid, exclude end_resid
        nb_resids_inbetween = 0
        for resid in cMISA.MISA.residue_mapping.new_resids:
            if resid >= begin_resid and resid < end_resid:
                nb_resids_inbetween += 1
        return nb_resids_inbetween

    ## @}
