#!/usr/bin/python33
from argparse import ArgumentParser
import os
import re
from collections import defaultdict
import pdb

####################################################################
##\sbl_add_package_main_class{Multiple_interface_string_alignment, sbl-misa-mix::MISA_mix ,
##                            Create a combined figure from several MISA.,
##                            Extract the colored MISA of interest from the individual html files precedently created.
##                       }
#                            Input parameters:
#                              - args : cf. list of args at the end of the file

class MISA_mix:
    
    ## \name Constructions
    ## @{
    
    ## Default constructor
    def __init__(self, args):
        self.verbose = args.verbose # (int)
        self.mix_ifile   = args.mix_ifile # path to the mix-ifile
        self.prefix  = args.prefix # (str) prefix to append at the beginning of the filename
        self.d       = [] # directory where the files are located '../data/results'
        self.odir    = args.odir # directory to store the output figure '../data/results'
        self.m       = [] # MISA_id to mix ['RBD-1', 'RBD-2', ...]
        self.c       = [] # coloring to display ['BSA',...]
    
    ## @}
    ## \name Load Files
    ## @{
    
    ## Parse the input file and create the corresponding combined figure
    def run(self):
        self.parse_mix_ifile()
        self.mixed_html = defaultdict(list) # self.mixed_html = {'header':header,'legend':legend,'MISA_id1':body_MISA_id1,...,'ender':ender}
        for directory in self.d:
            for dir_root, dirs, filenames in os.walk(directory):
                self.parse_html_files_from_directory(dir_root, filenames)
                    
                if "single-coloring-figures" in dirs: # If the user has passed as argument the same directory as in sbl-multiple_interface_string_alignment.py, without paying attention that the single_coloring_figures are in a subdirectory
                        for subdir_root, subdirs, subfilenames in os.walk(os.path.join(dir_root, "single-coloring-figures")):
                            self.parse_html_files_from_directory(subdir_root, subfilenames)
        self.create_mixed_fig()
    
    
    ## Parse the input file containing the specs of the figure
    def parse_mix_ifile(self):
        with open(self.mix_ifile, 'r') as mix_ifile:
            lines = mix_ifile.readlines()
            for line in lines:
                if line[0] != '\n':
                    if not re.search("^#", line): # Otherwise it's a comment
                        
                        # Extract the localisation
                        if re.search("^localisation", line):
                            re_all_localisations = re.findall("\(([\w,\-\.\_\/\s\,]+)\)", line) # localisation (../data/pre-figures-MISA/fig1/MISA, ../data/MISA2 )
                            if len(re_all_localisations) > 0:
                                list_localisations = re.findall("\s*([\w\-\.\/]+)[\s\,]*", re_all_localisations[0]) # ./data/MISA1, ./data/MISA2
                                if self.verbose in [1,3]:
                                    print('Directory where to find the individual figures : ', list_localisations)
                                self.d = list_localisations

                        # Extract the MISA_ids
                        if re.search("^misa_chain_id", line):
                            re_all_misa_chain_ids = re.findall("\(([\w,\-\.\_\/\s\,]+)\)", line) # misa_chain_id (SARS-CoV-1-RBD, SARS-CoV-2-RBD)
                            if len(re_all_misa_chain_ids) > 0:
                                list_misa_chain_ids = re.findall("\s*([\w\-\.\/]+)[\s\,]*", re_all_misa_chain_ids[0]) # SARS-CoV-1-RBD, SARS-CoV-2-RBD
                                if self.verbose in [1,3]:
                                    print('MISA chain ids of interest : ', list_misa_chain_ids)
                                self.m = list_misa_chain_ids
                                    
                        # Extract the coloring of interest
                        if re.search("^coloring", line):
                            re_all_colorings = re.findall("\(([\w,\-\.\_\/\s\,]+)\)", line) # coloring (SSE, BSA, Delta_ASA)
                            if len(re_all_colorings) > 0:
                                list_colorings = re.findall("\s*([\w\-\.\/]+)[\s\,]*", re_all_colorings[0]) # SSE, BSA, Delta_ASA
                                if self.verbose in [1,3]:
                                    print('Colorings of interest : ', list_colorings)
                                self.c = list_colorings

                              
    # Extract all the data from the specified directory matching one of the MISA id of interest and one of the coloring of interest 
    def parse_html_files_from_directory(self, dir_root, filenames):
        html_filenames = [filename for filename in filenames if '.html' in filename] # filter only the html files
        for coloring in self.c:
            for MISA_id in self.m:
                for ifn in html_filenames:
                    if coloring in ifn:
                        if MISA_id in ifn:
                            filepath = os.path.join(dir_root, ifn)
                            self.extract_html_data(filepath)
            
    
    ## Extract the relevant part of an HTML file containing one colored MISA
    def extract_html_data(self, filepath):
        # The different parts of the .html file are separated by tags, indicated by the .html comments (such as '<!-- body -->) (The spacing, at the center of the comment, is important)
        html_data_from_file = defaultdict(list) # To record one file
        with open(filepath) as f:
            try:
                lines = f.readlines()
            except:
                pdb.set_trace()
            tag = "" # To record in which part of the file we are
            re_tag = re.compile("<!-- ([\w\/\.\-\_]+) -->")
            for line in lines:
                rem = re_tag.search(line)
                if rem:
                    tag = rem.group(1)
                html_data_from_file[tag].append(line)
        for tag in html_data_from_file.keys():
            self.mixed_html[tag] = "".join(html_data_from_file[tag]) # Record the unified strings
            
    ## @}
    ## \name Basic Statistics
    ## @{
    
    ## Create the mixed fig by combining the different colored MISA and adding the legend
    def create_mixed_fig(self):
        mixed_fig = []
        mixed_fig.append(self.mixed_html['header'])
        mixed_fig.append("<i>Legend for the amino acids (aa) encoding :</i>\n\nFor aa not at the interface :\n<b>_</b>  if aa is missing\n<b>-</b> if aa is present\n\nFor aa at the interface :\n<b>*</b>  if aa is missing\n<b>X</b> if consensus aa (= most frequent among the bound structures, and in case of tie the first by alphabetical order)\n<b>x</b>  otherwise\n<i>(For bound structure files only) : </i>\n<b><i>x</i></b> or <b><i>X</i></b>  if the aa is part of the consensus interface but not part of the interface of this file )\n")
        for coloring in self.c:# SSE
            all_tags_one_coloring = {} # {MISA_id : tag} # A dic recording all the tag with the coloring 'coloring', indexed by the MISA_id
            re_coloring = re.compile("%s-([\w\/\.\-\_]+)" % coloring) # SSE-SARS_CoV_1_RBD
            for tag in self.mixed_html.keys():
                rem = re_coloring.search(tag)
                if rem:
                    MISA_id = rem.group(1) # We extract the MISA chain id
                    all_tags_one_coloring[MISA_id] = tag # We record the associate tag
            sorted_MISA_id = sorted(list(all_tags_one_coloring.keys())) # We sort the keys = the MISA chain id by alphabetical order
            for MISA_id in sorted_MISA_id: # We add the corresponding html string to the new figure
                #mixed_fig.append('\n<div style="width: 200px;  padding-top:10px; padding-bottom:10px;border: 1px solid #A0A0A0; text-align: center;background: #C0C0C0;">%s-%s</div>' % (coloring, MISA_id)) # Put the coloring and the MISA chain id in a frame
                mixed_fig.append("".join(self.mixed_html[all_tags_one_coloring[MISA_id]]))
        mixed_fig.append(self.mixed_html['ender']) 
        title = self.prefix + "_" + "_".join(self.c) + "_" + "_".join(self.m) + "_" + "mixed_figure"
        try:
            with open("%s/%s.html" % (self.odir, title), 'w') as html_file:
                html_file.write("".join(mixed_fig))
            if self.verbose in [2, 3]:
                print("created %s/%s.html" % (self.odir, title))
        except:
            #pdb.set_trace()
            pass
        
    ## @}
        
print('Running sbl-misa-mix.py')
parser = ArgumentParser()
parser.add_argument('--verbose', dest='verbose', nargs='?', metavar='0..3', type=int, choices=range(0, 4), default=0, help='Dump high level statistics : \n 0 (default) : no output get printed \n 1 (run level) : the program prints intermediate statistics on the task performed. \n 2 (final statistics) : the program prints the final statistics. \n 3 (all, implicit behavior if -v is used) : run level + final statistics.')
parser.add_argument('-v', dest='max_verbose', default=False, action='store_true')
#parser.add_argument('-d', action='append', help="Directory containing the MISA files to mix. Might be passed several times (Example : -d ../data1 -d ../data2). WARNING : the MISA_id from the files located in any of these directories should be mutually exclusive (if one is 'RBD' and another one is 'SARS-CoV-1-RBD', which contains 'RBD', it will create problems).")
parser.add_argument('-odir', default='.', help="Directory where to create the new figure.")
#parser.add_argument('-m', action='append', help="MISA_id to display. Example : -m SARS-CoV-1-RBD -m SARS-CoV-2-RBD. The data will come from the single coloring files (thus, the directory containing the single coloring files should be passed as argument).")
#parser.add_argument('-c', nargs='+', help="Coloring to display, among SSE, BSA, Delta_ASA and B_factor. Example : -c SSE B_factor")
parser.add_argument('-mix_ifile', default='""', help="Path to the spec file for the mixed figure")
parser.add_argument('-prefix', default='""', help="Prefix to append at the beginning of the figure filename")

args = parser.parse_args()
if args.max_verbose:
    args.verbose = 3
mixer = MISA_mix(args)
mixer.run()
print('Done')
