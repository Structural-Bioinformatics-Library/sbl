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

from Bio import PDB, AlignIO
from Bio.PDB import Polypeptide, PDBParser, Selection
from Bio.PDB.DSSP import dssp_dict_from_pdb_file
from weasyprint import HTML, CSS
from weasyprint.fonts import FontConfiguration

from SBL import iRMSD as irmsd

'''
INPUT :

1. directory containing the output of intervor run with --output-prefix (allow recovering the arguments passed to intervor)
2. the list of pdbfiles in a .txt file (denoted as 'ifile').
Each row from 'ifile' symbollicaly corresponds to one call to 'intervor' (especially for the 'partner_id'):

pdbfile (partner_id1, chain_id1, chain_name1, tag1) ... (partner_idK, chain_idK, chain_nameK, tagK)

Let's clarify it with two examples :

i) Antibody-Antigen Complex

./data/toto.pdb and ./data/tata.pdb contain two different versions from the same antibody-antigen complex, that we wish to compare.
- in ./data/toto.pdb we have: heavy_chain = C, light_chain = D, antigen = E
- in ./data/tata.pdb we have: heavy_chain = D, light_chain = E, antigen = A

One would call 'intervor' as follow :
- sbl-intervor-ABW-atomic.exe -f ./data/toto.pdb -P CD -P E
- sbl-intervor-ABW-atomic.exe -f ./data/tata.pdb -P DE -P A

Thus the corresponding lines in 'ifile' are :
./data/toto.pdb (A, A1, C, bound) (A, A2, D, bound) (B, B1, E, bound)
./data/tata.pdb (A, A1, D, bound) (A, A2, E, bound) (B, B1, A, bound)

WARNING :
The difference in the original naming from the homologous chains among the .pdb files is corrected by the coherence in the naming from :
- the partners (here, A corresponds always to the antibody)
- the different chains from each partner (here, A1 (resp. A2) denotes always the heavy (resp. light) chain)
- To avoid a bug, please pay attention to avoid :
    -> empty line ( = '\n')
    -> special characters (_,-,...)
    -> chain_id longer than 2 characters

ii) Bound vs. Unbound

Suppose we wish to compare the look of an interface between prot1 and prot2 in both cases : 'prot1 bound' vs 'prot1 unbound'.
- in ./data/tutu.pdb we have: chain_prot1 = A, chain_prot2 = B
- in ./data/titi.pdb we have: chain_prot1 = C

The corresponding lines in 'ifile' are :
./data/tutu.pdb (A, A1, A, bound) (B, B1, B, bound)
./data/titi.pdb (A, A1, C, unbound)

The fact that a chain is (un)bound is implicitly handled by the presence/absence of a corresponding intervor file :
'bound' or 'unbound' will be prefix-tag on the name from each produced alignment, so you can put whatever you want in this field.

########################################################################################

OUTPUT:

Returns a consensus plot in HTML format :

-> - if present aa not at the interface
-> _ if missing aa not at the interface
-> * if missing residue at the interface
-> capital letter if aa most frequent at the interface. In case of tie: use the lexico ordering
-> otherwise at the interface: lowercase letter

(Please note that the consensus aa at the interface are computed using the bound structures only)

with a color correspondence for the secondary structure :
dic_legend = {'H' : '4-turn helix', 'B' : 'Isolated beta-bridge residue', 'E' : 'Extended strand', 'G' : '3-turn helix', 'I' : '5-turn helix', 'T' : 'Hydrogen bonded turn', 'S' : 'Bend', 'N' : 'Other', 'M' : 'Missing Residue'}
'''


#### Parse the input data
# xfc
class Input_specification_parser:
    @staticmethod
    def parse_txt():
        file_specs = defaultdict(list) # A dictionnary : file_specs[(pdbid_k, bound_status)] = [(partner_id1, chain_name1, chain_id1, tag1), (partner_id2, chain_name2, chain_id2, tag2)... ], with bound_status in {'b','u'} according to the number of different partners
        pdb_complexes = defaultdict(list) # pdb_complexes[pdbid] = [{A: 'CD', 'B' : 'E'},{A: 'FG', 'B' : 'H'}...] (to handle cases when the same pdbid.pdb contains several complexes)
        pdb_id2path = {} # A dictionnary : pdb_id2path['6lzg'] = '../data/pdb-data/6lzg.pdb'
        # Parse the .txt ifile as described if the header
        with open(self.ifile, 'r') as ifile:
            lines = ifile.readlines()
            for line in lines:
                if line[0] != '\n':
                    pdbfile = re.findall("^[\w\/\.\-]+", line)[0]
                    pdbid = pdbfile.split('/')[-1].split('.pdb')[0]
                    list_tuples = re.findall("\(\s*([\w\s,\-]+)\s*\)", line)
                    new_pdb_complex = defaultdict(list)
                    for i,tple_str in enumerate(list_tuples):
                        splitted_tuple = tple_str.split(', ') # [partner_id, chain_name, chain_id, tag]
                        new_pdb_complex[splitted_tuple[0]].append(splitted_tuple[1])
                    bound_status = 'u' # Default is unbound
                    if len(new_pdb_complex.keys()) >= 2: # bound
                        bound_status = 'b'
                    for i,tple_str in enumerate(list_tuples):
                        splitted_tuple = tple_str.split(', ') # [partner_id, chain_name, chain_id, tag]
                        file_specs[(pdbid,bound_status)].append(tuple(splitted_tuple))
                    pdb_id2path[pdbid] = pdbfile
                    for key,val in new_pdb_complex.items():
                        new_pdb_complex[key] = "".join(val)
                    if bound_status == 'b':
                        pdb_complexes[pdbid].append(new_pdb_complex)
        self.pdb_id2path = pdb_id2path
        return file_specs, pdb_complexes



########################################################################################

class Record:
    def __init__(self, pdbid, pdbfile, chain, chain_id, tag, res_interface_index, res_interface_seq, bound):
        self.pdbid = pdbid # 6lzg
        self.bound = bound # Default is False
        self.pdbfile = pdbfile # ../data/pdb-data/6lzg.pdb
        self.chain = chain # A,B or C for 6vyb.pdb
        self.name = "%s-%s-%s" %(tag, pdbid, chain)
        self.chain_id = chain_id # A1 for example
        self.sequence = "" # "-------K----L..."
        self.tag = tag # 'bound'
        self.resolution = 0.0 # in Angstrom : initialized later
        (self.min_id, self.max_id) = (min(res_interface_index), max(res_interface_index)) if len(res_interface_index)>0 else (1,1) # 333, 520
        self.res_interface_index = res_interface_index # [417, 425...]
        self.res_interface_seq = res_interface_seq # [ARG, LYS,..]
        self.missing_res, self.present_res_names = [], {} # [112, 118,...],  {'111':'S',...}
        self.secondary_structure = {} # secondary_structure[resid] = H
        # Correspondence : {'H' : 'Alpha helix (4-12)', 'B' : 'Isolated beta-bridge residue', 'E' : 'Strand', 'G' : '3-10 helix', 'I' : 'Pi helix', 'T' : 'Turn', 'S' : 'Bend', '-' : None}
        self.diff_interface_res, self.diff_interface_resnames = set([]), set([]) # If self.bound : record the residues that are not at the interface in this file, but that are part of the interface in other files. They'll be displayed in italic.

    def complete_sequence(self, global_min_id, global_max_id): # So all the sequences have the same length
        to_append_before, to_append_after = self.min_id - global_min_id, global_max_id - self.max_id
        self.sequence = to_append_before * "-" + self.sequence + to_append_after * "-"

    def is_equal(self, record2):
        # A partial equality, necessary and sufficient for the output of both records to have an identical display
        if (self.chain_id == record2.chain_id) and (self.bound == record2.bound) and (set(self.missing_res) == set(record2.missing_res)) and (self.diff_interface_res == record2.diff_interface_res) and (self.diff_interface_resnames == record2.diff_interface_resnames) and (self.res_interface_seq == record2.res_interface_seq) and (self.res_interface_index == record2.res_interface_index) and (self.secondary_structure == record2.secondary_structure):
            return True
        return False

    def get_present_and_missing_res(self):
        p = PDBParser(QUIET=True)
        structure = p.get_structure('structure', self.pdbfile)
        self.missing_res = [residue['ssseq'] for residue in structure.header['missing_residues'] if (residue['insertion'] == None and residue['chain'] == self.chain and residue['ssseq'] >= self.min_id and residue['ssseq'] <= self.max_id)]
        self.present_res_names = {**{res.id[1]:Polypeptide.index_to_one(Polypeptide.three_to_index(res.get_resname())) for res in Selection.unfold_entities(structure[0][self.chain], 'R') if res.id[0] == ' ' and res.id[1] >= self.min_id and res.id[1] <= self.max_id}, **{res['ssseq']:Polypeptide.index_to_one(Polypeptide.three_to_index(res.get_resname())) for res in structure.header['missing_residues'] if (res['insertion'] != None and res['chain'] == self.chain and res['ssseq'] >= self.min_id and res['ssseq'] <= self.max_id)}}
        self.resolution = structure.header['resolution']
        # First list corresponds to the present residues, and second list to the replaced residues. Some or all of the replaced residues might be included in the first list, that's why we use a set.

    def create_string_sequence(self, dic_consensus, global_min_id, global_max_id):
        self.min_id, self.max_id = global_min_id, global_max_id
        len_sequence = self.max_id - self.min_id
        sequence_as_list = ['-' for i in range(len_sequence + 1)]
        for i,res_id_idx in enumerate(self.res_interface_index):
            sequence_as_list[res_id_idx - self.min_id] = self.res_interface_seq[i]

        # Write down every missing res with '_'
        self.get_present_and_missing_res()
        for miss_res in self.missing_res:
            sequence_as_list[miss_res - self.min_id] = '_'

        # Update this notation with "*" for the missing residues at the interface
        assert len(set(self.missing_res).intersection(set(list(self.present_res_names.keys())))) == 0
        missing_res_interface = set(list(dic_consensus.keys())).intersection(set(self.missing_res))
        present_res_in_ref_interface = set(list(dic_consensus.keys())).intersection(set(list(self.present_res_names.keys())))
        for miss_res_int in missing_res_interface:
            sequence_as_list[miss_res_int - self.min_id] = '*'

        # Display the present residues at the interface
        for pres_res_int in present_res_in_ref_interface: # There might be present residues in the reference interface which aren't present in the interface from this chain. We display them anyway, but in italic.
            if self.present_res_names[pres_res_int] == dic_consensus[pres_res_int]: # If this residue is the consensus residue : uppercase
                sequence_as_list[pres_res_int - self.min_id] = dic_consensus[pres_res_int]
            else: # If this residue isn't the consensus residue : lowercase
                sequence_as_list[pres_res_int - self.min_id] = self.present_res_names[pres_res_int].lower()

        # For the files of bound structures only : to display in italic the residues that are part from the consensus interface but not part from the file interface
        if self.bound:
            self.diff_interface_res = set(present_res_in_ref_interface) - set(self.res_interface_index)
            self.diff_interface_resnames = set([self.present_res_names[resid] for resid in self.diff_interface_res])
        self.sequence = "".join(sequence_as_list)

    def extract_secondary_structure(self):
        p = PDBParser()
        dssp_tuple = dssp_dict_from_pdb_file(self.pdbfile)
        dssp_dict = dssp_tuple[0] # dssp_dict[('A',(' ', 1, ' '))] = ('F', '-', 86, -121.2, 127.9, 1546, -2, -0.3, -84, -0.1, -119, -0.2, -2, -0.0)
        for resid in self.present_res_names.keys():
            # We replace the '-' character for None by 'N'
            self.secondary_structure[resid] = dssp_dict[(self.chain, (' ',resid,' '))][1] if dssp_dict[(self.chain, (' ',resid,' '))][1] != '-' else 'N'
        for resid in self.missing_res:
            self.secondary_structure[resid] = 'M'

    def translated_sequence(self, begin_idx, end_idx):
        # Translate a portion of the sequence (defined by begin_idx and end_idx) to CSS format, with the appropriate color code.
        color_correspondence = {'H' : '#FF0000', 'B' : '#00B5FF', 'E' : '#0500FF', 'G' : '#FF6E00', 'I' : '#B30000', 'T' : '#CF8C01', 'S' : '#07C700', 'N' : '#000000', 'M' : '#636563'}
        new_sequence = []
        for idx in range(begin_idx, end_idx):
            if idx in self.diff_interface_res : # cf. def self.diff_interface_res
                new_sequence.append('<i><span id="%s">%s</span></i>' % (self.secondary_structure[idx],self.sequence[idx - self.min_id]))
            else:
                new_sequence.append('<span id="%s">%s</span>' % (self.secondary_structure[idx],self.sequence[idx - self.min_id]))
        new_sequence.append('\n')
        return "".join(new_sequence)



########################################################################################
class Intervor_Run_Parser:
    def __init__(self, pdbid, list_specs):
        self.bound = False # A flag to record if the structure is bound : default = No
        self.pdbid = pdbid # 'toto'
        self.pdb_complexes = [] # [{A: 'CD', 'B' : 'E'},{A: 'FG', 'B' : 'H'}...] where A1 = C, A2 = D and B1 = E, (and so on if toto.pdb contains several homologous complexes)
        self.partner2chain = defaultdict(list) # partner2chain['A'] = ['C','D']
        self.chainid2chain = defaultdict(list) # chainid2chain['A1'] = ['C','D']
        self.chain2partner = {} # chain2partner['C'] = (A, A1)
        self.chain2tag = {} # chain2tag['C'] = 'bound'
        self.chain2record = {} # chain2record['C'] = Record(...)
        for spec in list_specs: # spec = (partner_id, chain_name, chain_id, tag)
            self.partner2chain[spec[0]].append(spec[1])
            self.chainid2chain[spec[2]].append(spec[1])
            self.chain2tag[spec[1]] = spec[3]
            self.chain2partner[spec[1]] = (spec[0], spec[2])

########################################################################################

class Group_Chain_ID:
    def __init__(self, chain_id, prefix):
        self.chain_id = chain_id # A1
        self.prefix = prefix # Prefix for the output filenames
        self.extreme_indexes = (0,0) # min_id and max_id among all the Records from all_records
        self.all_records = [] # [Record(...), Record(...),..]
        self.dic_consensus = {} # {417 : ARG, 420 : LYS,...} <=> at position 417, ARG is the most frequent residue, at position 420 it's LYS ...
        self.equal_records = defaultdict(list) # {'record_name_A':['record_name_B',...]} <=> these records have the same output

    def get_extreme_indexes(self):
        mins_id, maxs_id = [], [] # To record min_id and max_id from each record
        for record in self.all_records:
            if len(record.res_interface_index) > 0: # Filter some degenerate cases where the whole interface is missing
                mins_id.append(record.min_id)
                maxs_id.append(record.max_id)
        self.extreme_indexes = (min(mins_id), max(maxs_id))


    def create_string_sequences(self):
        for record in self.all_records:
            record.create_string_sequence(self.dic_consensus, self.extreme_indexes[0], self.extreme_indexes[1])


    def gather_equal_records(self):
        # We wish to identify identical records, and record them as follow in equal_records: {representant_record.name : [names, from, all, identical, records]}
        all_pair_names = []
        for pair in itertools.combinations(self.all_records,2):
            # As self.all_records is ordered, and as itertools.combinations preserves the order
            # we don't need to construct an union-find structure, but just to take as representant_record the record pair[0]
            if pair[0].is_equal(pair[1]):
                self.equal_records[pair[0].name].append(pair[1].name)


    def add_secondary_structure(self):
        for record in self.all_records:
            record.extract_secondary_structure()


#### Create output files


    def header_html(self):
        # Create the header from the HTML file, including color correspondence with the secondary structure, and the associated legend
        dic_legend = {'H' : '4-turn helix', 'B' : 'Isolated beta-bridge residue', 'E' : 'Extended strand', 'G' : '3-turn helix', 'I' : '5-turn helix', 'T' : 'Hydrogen bonded turn', 'S' : 'Bend', 'N' : 'Other', 'M' : 'Missing Residue'}
        dic_correspondence = {'G' : '#E88E04', 'H' : '#E84904', 'I' : '#E80704', 'B' : '#0476E8', 'E' : '#0E04E8', 'S' : '#8CD102','T' : '#029335',  'N' : '#633604',  'M' : '#636563'}
        legend = ['<i>Legend for the amino acids (aa) encoding :</i>\n \n For aa not at the interface :\n   <b>_</b>  if aa is missing\n   <b>-</b> if aa is present\n \n For aa at the interface :\n   <b>*</b>  if aa is missing\n   <b>X</b> if consensus aa (= most frequent among the bound structures, and in case of tie the first by alphabetical order)\n   <b>x</b>  otherwise \n   <i>(For bound structure files only) : </i>\n   <b><i>x</i></b> or <b><i>X</i></b>  if the aa is part of the consensus interface but not part of the interface of this file \n \n' ]
        legend.append('<i>Color scheme for secondary structures :</i>')
        header = ['<!DOCTYPE html>\n<html lang = "en-US"> \n <head>\n <meta charset = "UTF-8">\n <style> \n']
        header.append('#resid {\n font-family: DejaVu Sans Mono;\n font-size: 10px\n; line-height: small\n}')
        n_items_by_row = 5 # Number of legend items by row
        for i,(key,val) in enumerate(dic_correspondence.items()):
            header.append('#%s { \ncolor: %s;\n font-family: DejaVu Sans Mono; \n;font-size: 10px\n; line-height: small\n   } \n' % (key,val))
            if i%n_items_by_row == 0:
                legend.append('\n')
            legend.append('<span id="%s">%s</span>  -  ' % (key,dic_legend[key]))

        legend.append('\n\n')
        header.append(' </style>\n </head>\n <body>\n <pre contenteditable="true" style="font-size: 11px; ">\n')
        header.append("".join(legend))
        ender  = '\n</pre>\n </body>\n</html>'
        return "".join(header), ender


    def create_output_files(self, odir):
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
        self.generate_html_pdf(dic_between_space, len_align, odir)

    @staticmethod
    def roundupperten(x): # Helper function to round up an interger to the nearest upper ten
        return x if x % 10 == 0 else x + 10 - x % 10

    def create_block_sequences(self, html_string, dic_between_space, begin_idx, end_idx):
        # Display a block of i-string alignment from begin_idx up to end_idx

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
            index_list.append('<span id="M">%s</span>' %(index_partial_seq))
            marquer_list.append('<span id="M">%s</span>' %(marquer_partial_seq))

            # Then from ten to ten
            if ten_idx < end_idx:
                for i in range(math.ceil((end_idx - ten_idx)/10)):
                    index_i = ten_idx + i*10
                    n_dash  = min(index_i + 10,end_idx) - index_i - len(str(index_i))
                    index_partial_seq = "".join([str(index_i)] + ['-' for i in range(n_dash)])
                    marquer_partial_seq = "".join(['|'] + [' ' for i in range(n_dash + len(str(index_i)) - 1)])
                    index_list.append('<span id="M">%s</span>' %(index_partial_seq))
                    marquer_list.append('<span id="M">%s</span>' %(marquer_partial_seq))
            index_list.append('\n'), marquer_list.append('\n')
            sequence_str, marquer_str = "".join(index_list), "".join(marquer_list)
        html_string.append('<span id="resid">%s%s  </span>' %('Residue Index', dic_between_space["Residue Index"]))
        html_string.append(sequence_str)
        html_string.append('<span id="resid">%s%s</span>' %('               ', dic_between_space["Residue Index"])) # For correct alignment
        html_string.append(marquer_str)

        # Display of the record sequences
        to_print_record_names = set(record_i.name for record_i in self.all_records) - set([record_i for list_record in self.equal_records.values() for record_i in list_record])
        for record in self.all_records:
            if record.name in to_print_record_names:
                record_print = "%s with res :%s" %(record.name, str(record.resolution))
                html_string.append('<span id="resid">%s A%s</span>' %(record_print, dic_between_space[record_print]))
                html_string.append("<b>%s</b>\n" % record.translated_sequence(begin_idx, end_idx))
                if record.name in self.equal_records.keys():
                    html_string.append('<span id="resid">identical to : %s</span>\n' %(" - ".join(self.equal_records[record.name])))
        html_string.append("\n")

        return html_string


    def generate_html_pdf(self, dic_between_space, len_align, odir):
        header, ender = self.header_html()

        # Full length sequence in one time
        html_string = [header]
        html_string = self.create_block_sequences(html_string, dic_between_space, self.extreme_indexes[0], self.extreme_indexes[1])
        html_string.append(ender)
        with open("%s/%s-%s_string_alignment_interface.html" % (odir, self.prefix, self.chain_id), 'w') as html_file:
            html_file.write("".join(html_string))

        # Splitted sequence, for printing reasons
        html_string = [header]
        begin_idx, end_idx = self.extreme_indexes[0],min(self.extreme_indexes[0] + len_align, self.extreme_indexes[1]) # Portion of sequence currently translated
        for portion in range( math.ceil((self.extreme_indexes[1]-self.extreme_indexes[0]) / len_align) ):
            html_string = self.create_block_sequences(html_string, dic_between_space, begin_idx, end_idx)
            begin_idx += len_align
            end_idx    = min(end_idx + len_align, self.extreme_indexes[1])
        html_string.append(ender)

        font_config = FontConfiguration()
        html = HTML(string="".join(html_string))
        css = CSS(string='''
        @font-face {
            font-family: DejaVu Sans Mono;
        }
        pre { font-family: Gentium }''', font_config=font_config)
        html.write_pdf(
        "%s/%s-%s_string_alignment_interface.pdf" % (odir, self.prefix, self.chain_id), stylesheets=[css],
        font_config=font_config)
########################################################################################

class Project:
    def __init__(self, args):
        self.pdir, self.odir, self.ifile, self.idir, self.rdir = args.pdir, args.odir, args.ifile, args.idir, args.rdir
        self.prefix = args.prefix # A prefix to put on outputfiles, default is ""
        self.all_irp = [] # To record all the Intervor_Run_Parser -> intermediary step before converting them to Group_Chain_ID
        self.all_gci = {} # all_gci['A1'] = Group_Chain_ID('A1') To record all the Group_Chain_ID : allow to pdb_complex structure by same chain_ID
        self.pdb_id2path = {} # pdb_id2path['6lzg'] = '../data/pdb-data/6lzg.pdb'
        self.all_chain_ids = [] # ['A1', 'A2', 'B1']

############### First step : Extract the sequence at the interface for each chain of each file

    def compute_interface(self, file_specs, pdb_complexes, intrvr_files):
        bound_files   = [pdbid for (pdbid,bound_status) in file_specs.keys() if bound_status == 'b']
        unbound_files = [pdbid for (pdbid,bound_status) in file_specs.keys() if bound_status == 'u']
        for pdbid in bound_files:
            irp = Intervor_Run_Parser(pdbid, file_specs[(pdbid,'b')])
            self.all_irp.append( self.parse_intervor_output(irp, pdb_complexes) )


        self.gather_by_chain_ids()
        self.create_dic_consensus()

        for pdbid in unbound_files:
            irp = Intervor_Run_Parser(pdbid, file_specs[(pdbid,'u')])
            self.create_unbound_gci(irp)


#### Parse the input data
    def parse_txt(self):
        file_specs = defaultdict(list) # A dictionnary : file_specs[(pdbid_k, bound_status)] = [(partner_id1, chain_name1, chain_id1, tag1), (partner_id2, chain_name2, chain_id2, tag2)... ], with bound_status in {'b','u'} according to the number of different partners
        pdb_complexes = defaultdict(list) # pdb_complexes[pdbid] = [{A: 'CD', 'B' : 'E'},{A: 'FG', 'B' : 'H'}...] (to handle cases when the same pdbid.pdb contains several complexes)
        pdb_id2path = {} # A dictionnary : pdb_id2path['6lzg'] = '../data/pdb-data/6lzg.pdb'
        # Parse the .txt ifile as described if the header
        with open(self.ifile, 'r') as ifile:
            lines = ifile.readlines()
            for line in lines:
                if line[0] != '\n':
                    pdbfile = re.findall("^[\w\/\.\-]+", line)[0]
                    pdbid = pdbfile.split('/')[-1].split('.pdb')[0]
                    list_tuples = re.findall("\(\s*([\w\s,\-]+)\s*\)", line)
                    new_pdb_complex = defaultdict(list)
                    for i,tple_str in enumerate(list_tuples):
                        splitted_tuple = tple_str.split(', ') # [partner_id, chain_name, chain_id, tag]
                        new_pdb_complex[splitted_tuple[0]].append(splitted_tuple[1])
                    bound_status = 'u' # Default is unbound
                    if len(new_pdb_complex.keys()) >= 2: # bound
                        bound_status = 'b'
                    for i,tple_str in enumerate(list_tuples):
                        splitted_tuple = tple_str.split(', ') # [partner_id, chain_name, chain_id, tag]
                        file_specs[(pdbid,bound_status)].append(tuple(splitted_tuple))
                    pdb_id2path[pdbid] = pdbfile
                    for key,val in new_pdb_complex.items():
                        new_pdb_complex[key] = "".join(val)
                    if bound_status == 'b':
                        pdb_complexes[pdbid].append(new_pdb_complex)
        self.pdb_id2path = pdb_id2path
        return file_specs, pdb_complexes


    def parse_intervor_filenames(self):
        intrvr_files = {} # {pdbid : (chains_partnerA,chains_partnerB),...}
        # to parse : sbl-intervor-ABW-atomic__radius_water_1dot4__f_6m17__P_E__P_B___alpha_0__AB__interfaces.xml
        re_filename = re.compile("__f_([\w]+)__P_([A-Z]+)__P_([A-Z]+)")
        for r, d, f in os.walk(self.idir):
            for ifn in f:
                if 'interfaces.xml' in ifn:
                    rem = re_filename.search(ifn)
                    if rem:
                        pdbid, chains_partnerA, chains_partnerB = rem.group(1), rem.group(2), rem.group(3)
                        intrvr_files[pdbid] = (chains_partnerA, chains_partnerB)
        return intrvr_files

#### Following function are used to create records from Intervor_Run_Parser

    def create_record_from_res_index(self, irp, chain, res_index):
        # Select all the present residues among the residues listed in res_index
        p = PDBParser(QUIET=True)
        structure = p.get_structure('structure', self.pdb_id2path[irp.pdbid])
        res_interface_index, res_interface_seq = [], []
        for resid in res_index:
            try: # if resid does exist
                res = structure[0][chain][resid].get_resname()
                res_interface_seq.append(Polypeptide.index_to_one(Polypeptide.three_to_index(res)))
                res_interface_index.append(resid)
            except:
                pass
        return Record(irp.pdbid, self.pdb_id2path[irp.pdbid], chain, irp.chain2partner[chain][1], irp.chain2tag[chain], res_interface_index, res_interface_seq, irp.bound)


#### For bound files, we use sbl-intervor-ABW-atomic-interface-string.py to extract interface

    def extract_interface(self, irp, chain):
        with open("%s/%s_%s_interface_resids.txt" %(self.pdir, irp.pdbid, chain), 'r') as file:
                res_index = file.readline().split(" ")
        res_index = [int(res_id) for res_id in res_index]
        irp.bound = True
        return self.create_record_from_res_index(irp, chain, res_index)


    def parse_intervor_output(self, irp, pdb_complexes):
        # Parse the intervor output in the self.idir directory
        intrvr_parser = shutil.which('sbl-intervor-ABW-atomic-interface-string.py')
        for pdb_complex in pdb_complexes[irp.pdbid]: # {'A':'CD','B':'D'}
            cmd = "python %s -f %s -p %s -q %s -d %s -m %s -o %s" % (intrvr_parser, self.pdb_id2path[irp.pdbid], pdb_complex[list(pdb_complex.keys())[0]], pdb_complex[list(pdb_complex.keys())[1]], self.idir, 'ABW', self.pdir)
            print(cmd)
            os.system(cmd)
        for chain in irp.chain2tag.keys():
            irp.chain2record[chain] = self.extract_interface(irp, chain)
            irp.bound = True
        return irp


#### It's more practical to gather Records by Chain ID rather than by original file : we translate IRP into GCI
#xfc: explain somewhere the acronyms IRP and GCI
    def gather_by_chain_ids(self):
        # First we recall all the different possible chain ids (A1, A2,..)
        partner_chain_ids = set([irp.chain2partner[key][1] for irp in self.all_irp for key in irp.chain2partner.keys()])
        self.all_chain_ids = list(partner_chain_ids)
        for chain_id in self.all_chain_ids:
            gci = Group_Chain_ID(chain_id, self.prefix)
            for irp in self.all_irp:
                for record in [ irp.chain2record[chain] for chain in irp.chainid2chain[chain_id]]:
                    if record.chain_id == chain_id:
                        gci.all_records.append(record)
            self.all_gci[chain_id] = gci


#### We extract consensus sequence for each GCI

    def create_dic_consensus(self):
        # We initialize the dic for each of the GCI = each of the chain ids
        dic_occurence, dic_consensus = {}, {}
        for chain_id in self.all_chain_ids:
            dic_occurence[chain_id] = defaultdict(list)

        # We fill dic_occurence
        for irp in self.all_irp:
            for record in irp.chain2record.values():
                for i,res_id in enumerate(record.res_interface_index):
                    dic_occurence[record.chain_id][res_id].append(record.res_interface_seq[i])
        # Then we fill dic_consensus from dic_occurence
        for chain_id in self.all_chain_ids:
            for res_id in dic_occurence[chain_id].keys(): # We record only the most frequent aa
                aminoacids = sorted(list(set(dic_occurence[chain_id][res_id])))
                self.all_gci[chain_id].dic_consensus[res_id] = max(aminoacids, key=dic_occurence[chain_id][res_id].count) # The most common aa at this position, converted in 1-letter code


#### For unbound files, we compare their sequence with the consensus sequence at interface, and directly create appropriate GCIs

    def create_unbound_gci(self, irp):
        for chain in irp.chain2tag.keys():
            chain_id = irp.chain2partner[chain][1]
            ref_index = list(self.all_gci[chain_id].dic_consensus.keys()) # [417, ... ]
            self.all_gci[chain_id].all_records.append(self.create_record_from_res_index(irp, chain, ref_index))


############### Second step : Harmonize the different records (by chain_id), and add the information about the missing residues and the secondary structure

    def harmonize_records(self):
        for chain_id in self.all_chain_ids:
            self.all_gci[chain_id].get_extreme_indexes()
            self.all_gci[chain_id].create_string_sequences()
            self.all_gci[chain_id].add_secondary_structure()

############### Third step : Create one HTML and one PDF colored file for each chain_id

    def create_output_files(self):
        for chain_id in self.all_chain_ids:
            self.all_gci[chain_id].create_output_files(self.odir)

############### Fourth step : Compute the i-rmsd for each chain_id

    def compute_irmsd(self):
        for chain_id in self.all_chain_ids:
            print(self.prefix)
            irmsd.Create_And_Compute_iRMSD(self.all_gci[chain_id], self.rdir, self.prefix).run()

############### Global run
    def run(self):
        # Parse input data
        # xfc
        file_specs, pdb_complexes = self.parse_txt(self.ifile)

        intrvr_files = self.parse_intervor_filenames()

        self.compute_interface(file_specs, pdb_complexes, intrvr_files)
        self.harmonize_records()
        self.create_output_files()
        self.compute_irmsd()
