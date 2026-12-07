import os, sys
import re
import numpy as np
import pandas as pd
import math as math
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import shutil
import pickle
import pdb
import itertools

from Bio.PDB import *
from Bio import AlignIO, SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from SBL.Resid_with_ic import Resid_with_ic

def structure_parser_for_file(structure_file, **kwargs):
    if structure_file.lower().endswith(('.cif', '.mmcif')):
        kwargs.pop('PERMISSIVE', None)
        return MMCIFParser(**kwargs)
    return PDBParser(**kwargs)

def structure_resolution(structure, structure_file):
    resolution = structure.header.get('resolution')
    if resolution is not None:
        return resolution
    try:
        with open(structure_file, 'r') as pdb_file:
            for line in pdb_file:
                rem = re.search(r"RESOLUTION RANGE HIGH\s*\(ANGSTROMS\)\s*:\s*([\d.]+)", line)
                if rem:
                    return float(rem.group(1))
    except OSError:
        pass
    return resolution

def residue_sort_key(resid):
    if isinstance(resid, tuple) and len(resid) >= 3:
        return (resid[1], resid[2])
    return (resid, ' ')

def residue_id_to_string(resid):
    if isinstance(resid, tuple) and len(resid) >= 3:
        ins_code = '' if resid[2] == ' ' else resid[2]
        return "%s%s" % (resid[1], ins_code)
    return str(resid)

def compact_display_windows(
    windows: list[tuple],
    displayed_resids: list[tuple],
    interface_resids: set[tuple],
    minimum_length: int | None,
) -> list[tuple]:
    """Split plot windows around long empty runs, keeping insertion-code groups intact."""
    if minimum_length is None:
        return list(windows)
    if minimum_length <= 0:
        raise ValueError("xrange length must be positive")

    compacted_windows = []
    for window_start, window_end in windows:
        window_resids = [
            resid
            for resid in displayed_resids
            if window_start <= resid <= window_end
        ]
        residue_groups = [
            list(group)
            for _, group in itertools.groupby(window_resids, key=lambda resid: resid[1])
        ]
        segment_start = window_start
        group_index = 0

        while group_index < len(residue_groups):
            if any(resid in interface_resids for resid in residue_groups[group_index]):
                group_index += 1
                continue

            gap_start = group_index
            gap_length = 0
            while (
                group_index < len(residue_groups)
                and not any(resid in interface_resids for resid in residue_groups[group_index])
            ):
                gap_length += len(residue_groups[group_index])
                group_index += 1

            if gap_length < minimum_length:
                continue

            if gap_start > 0 and segment_start is not None:
                compacted_windows.append(
                    (segment_start, residue_groups[gap_start - 1][-1])
                )
            segment_start = (
                residue_groups[group_index][0]
                if group_index < len(residue_groups)
                else None
            )

        if segment_start is not None:
            compacted_windows.append((segment_start, window_end))

    return compacted_windows


##\sbl_add_package_main_class{Multiple_interface_string_alignment, SBL::Multiple_interface_string_alignment::MISA_input_specification_parser ,
##                            Read the specification file and input data.,
##                            Parse the input file\, extract the coloring information and run\, if necessary\, vorlume and intervor.
##                       }

#                            Parse the input file, containing all the chains to compare. If no option --no_intervor is specified, run sbl-intervor-ABW-atomic.exe, and if no option --no_vorlume run sbl-vorlume-pdb.exe. It also extracts the coloring information, either from the PDB file or from the vorlume output file (depending on the chosen coloring mode).
#                            Input parameters : - ifile (str : path to a .txt file) : each line is organized as follows : path/to/pdbfile (intervor_partnerid, chain, MISA_id, tag) (...) (cf. User Manual for more details)
#                                               - idir (str : path to a directory)  : directory where to store intervor output files (or to look for them if they're already provided)
#                                               - run_intervor (bool) : if True, intervor is recomputed on each pair of chain of interest, according to ifile
#                                               - vdir (str : path to a directory) : directory where to store vorlume output files (or to look for them if they're already provided)
#                                               - run_vorlume (bool) : if True, vorlume is recomputed for each pdbfile.
#                                               - verbose (int) : int between 0 (no verbosity) and 3 (max verbosity).
#                                               - p (str) : str between 1 and 5 for the occupancy-policy
#                                               - load_water (bool) : if True, load water molecules in Intervor and VORLUME.
class MISA_preprocessor:

    ## \name Constructions
    ## @{

    ## Default constructor
    def __init__(self, ifile, idir, pdir, run_intervor, vdir, run_vorlume, verbose, p, pymol_export=False, load_water=True):
        self.ifile          = ifile
        self.idir           = idir # where to store/ look for intervor output files
        self.pdir           = pdir
        self.run_intervor   = run_intervor # bool
        self.vdir           = vdir # where to store/ look for vorlume output files
        self.run_vorlume    = run_vorlume # bool
        self.verbose        = verbose # int between 0 and 3
        self.p              = p # occupancy policy, str between '1' and '5'
        self.pymol_export   = pymol_export
        self.load_water     = load_water

    def water_option(self):
        return " --water" if self.load_water else ""

    ## Handle the parsing from the ifile\, from the vorlume and from the intervor data
    # Parse intervor output data if --no_intervor, otherwise intervor ouput data are (re)computed
    def run(self):
        file_specs, bound_pdb_complexes, unbound_pdb_complexes, pdb_id2path, windows = self.parse_txt()
        self.extract_misa_chain_ids(file_specs)
        windows = self.adapt_windows(windows)
        if self.run_intervor:
            if self.verbose in [1,3]:
                print('running intervor')
        if self.run_vorlume:
            if self.verbose in [1,3]:
                print('running vorlume')
            misa_id2intervor_partners = self.valid_vorlume_complexes(file_specs, bound_pdb_complexes, unbound_pdb_complexes)
        if self.run_intervor and self.run_vorlume:
            # Keep each calculation batch serial, but run the two independent batches together.
            with ThreadPoolExecutor(max_workers=2) as executor:
                intervor_future = executor.submit(self.run_intervor_calculation, file_specs, bound_pdb_complexes, pdb_id2path, pymol_export=self.pymol_export)
                vorlume_future = executor.submit(self.run_vorlume_calculation, misa_id2intervor_partners, pdb_id2path)
                intervor_future.result()
                vorlume_future.result()
        elif self.run_intervor:
            self.run_intervor_calculation(file_specs, bound_pdb_complexes, pdb_id2path, pymol_export=self.pymol_export)
        elif self.run_vorlume:
            self.run_vorlume_calculation(misa_id2intervor_partners, pdb_id2path)
        self.parse_intervor_output(bound_pdb_complexes, pdb_id2path)
        return file_specs, bound_pdb_complexes, pdb_id2path, windows

    ## @}
    ## \name Load Files
    ## @{

    ## Parse the ifile
    # file_specs[('6yla', 'b')] = [('A', 'H', 'heavy', 'heavychain'), ('A', 'L', 'light', 'lightchain') ('spike', 'E', 'rbd', 'rbm')... ], with bound_status = 'b' (for 'bound') if there is more than one different intervor_partner (here 'spike' and 'A' on the corresponding line of ifile, and bound_status = 'u' otherwise.
    # bound_pdb_complexes['6yla'] = [{'antibody': 'HL', 'rbd' : 'E'},{'antibody': 'BC', 'rbd' : 'A'}...] (to handle cases when the same .pdb file contains several complexes)
    # unbound_pdb_complexes['xxxx'] = [{'antibody': EF},{'antibody': LM}...]
    # pdb_id2path['6lzg'] = '../data/pdb-data/6lzg.pdb'
    # windows['rbd_0'] = (410, 523)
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
                    re_window = re.compile(r"\[([\w, -._]+)\]")
                    rem = re_window.search(line)
                    if rem:
                        if self.verbose in [1,3]:
                            print('window found ', rem.group(1))
                        window_spec     = rem.group(1) # 'MISA_id (begin_idx_1, end_idx_1) (begin_idx_2, end_idx_2)...'
                        MISA_id_window  = re.findall(r"^[\w\.\-\_\/]+", window_spec)[0] # MISA_id associated to the window
                        list_subwindows = re.findall(r"\((\s*[\d]+[\s,-]+[\d]+\s*)\)", window_spec) # [ 'begin_idx_1, end_idx_1', 'begin_idx_2, end_idx_2', ...]
                        re_subwindow    = re.compile(r"(\d+)[\s\-\,]+(\d+)")
                        for subwindows in list_subwindows: # 'begin_idx_1, end_idx_1'
                            (begin_idx, end_idx) = (int(re_subwindow.search(subwindows).group(1)), int(re_subwindow.search(subwindows).group(2)))
                            windows[MISA_id_window].append(((' ', begin_idx, ' ') , (' ', end_idx, ' ')))
                    else: # Either a window spec, or an intervor spec on a line
                        pdbfile_match = re.findall(r"^[\w\/\.\-\_]+", line) # Handle blank lines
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
        pdbid           = os.path.splitext(os.path.basename(pdbfile))[0]
        list_tuples     = re.findall(r"\(\s*([\w\s,\-\_]+)\s*\)", line)
        new_pdb_complex = defaultdict(list)
        misa_chain_ids  = {} # misa_chain_ids[chain_name] = misa_chain_id
        for i,tple_str in enumerate(list_tuples):
            # splitted_tuple = tple_str.split(', ')
            splitted_tuple = re.findall(r'[\w\-\.\_]+', tple_str) # [intervor_partner_id, chain_name, MISA_id, tag]
            new_pdb_complex[splitted_tuple[2]].append(splitted_tuple[1])
            misa_chain_ids[splitted_tuple[1]] = splitted_tuple[2] + "_" + str(new_pdb_complex[splitted_tuple[2]].index(splitted_tuple[1])) # antibody_0
        bound_status = 'u' # Default is unbound
        if len(new_pdb_complex.keys()) >= 2: # bound structures, because they are two intervor partners
            bound_status = 'b'
        for i,tple_str in enumerate(list_tuples):
            # splitted_tuple = tple_str.split(', ') # [intervor_partner_id, chain_name, MISA_id, tag]
            splitted_tuple = re.findall(r'[\w\-\.\_]+', tple_str) # [intervor_partner_id, chain_name, MISA_id, tag]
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
    ## \name Internal Methods
    ## @{

    ## Run intervor on all bound PDB files
    def run_intervor_calculation(self, file_specs, bound_pdb_complexes, pdb_id2path, pymol_export=False):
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
                self._run_intervor_calculation(pdb_id2path[pdbid], pdb_complex[intervor_partners[0]], pdb_complex[intervor_partners[1]], pymol_export=pymol_export)

    ## Call to intervor
    # pymol_export is not used here; both viewer outputs are requested in one call
    def _run_intervor_calculation(self, pdbfile, chain_intervor_partner_A, chain_intervor_partner_B, pymol_export=False):
        exe = shutil.which('sbl-intervor-ABW-atomic.exe')
        try:
            assert exe != None
        except:
            print('sbl-intervor-ABW-atomic.exe not in PATH')
        cmd = "%s -f %s -P %s -P %s%s --output-prefix -p %s --directory %s --verbose %s --bsa" % (exe, pdbfile, chain_intervor_partner_A, chain_intervor_partner_B, self.water_option(), self.p, self.idir, str(self.verbose))
        cmd += " --interface-viewer pymol vmd"
        if self.verbose in [1,3]:
            print(cmd)
        os.system(cmd)


    ## Run vorlume on all PDB files
    def run_vorlume_calculation(self, misa_id2intervor_partners, pdb_id2path):
        exe = shutil.which('sbl-vorlume-pdb.exe')
        try:
            assert exe != None
        except:
            print('sbl-vorlume-pdb.exe not in PATH')
        for list_indiv_partners in misa_id2intervor_partners.values():
            for pdbid, chains in list_indiv_partners:
                output_prefix = 'pdbid_%s__loaded_chains_%s' % (pdbid, chains)
                cmd = "%s -f %s --load-chains %s%s -o %s -p %s --directory %s --verbose %s" %(exe, pdb_id2path[pdbid], chains, self.water_option(), output_prefix, self.p, self.vdir, str(self.verbose))
                if self.verbose in [1,3]:
                    print(cmd)
                os.system(cmd)


    ## Create a map between the MISA ids and the associated MISA Chain ids
    def extract_misa_chain_ids(self, file_specs):
        self.misa_id2misa_chain_ids = defaultdict(set) # misa_id2misa_chain_ids['antibody'] = ['antibody-A0','antibody-A1']
        for value in file_specs.values(): # value = [('A', 'H', 'antibody', 'heavychain', 'antibody_0'), ('A', 'L', 'antibody', 'lightchain', 'antibody_1') ('B', 'E', 'rbd', 'rbm', 'rbd_0')... ]
            # First we gather all the MISA_id associated to each intervor partner
            for chain_spec in value: # ('A', 'H', 'antibody', 'heavychain', 'antibody-A0')
                self.misa_id2misa_chain_ids[chain_spec[2]].add(chain_spec[4])


    ## If the provided windows are provided with the MISA id instead of the MISA chain id\, attribute the window to every chain composing the MISA id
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
                        if misa_id_complex == misa_id:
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


    ## Parse intervor output in the idir directory
    def parse_intervor_output(self, bound_pdb_complexes, pdb_id2path):
        intrvr_parser = shutil.which('sbl-misa-generator.py')
        try:
            assert intrvr_parser != None
        except:
            print('sbl-misa-generator.py not found in your PATH')
            sys.exit()
        for pdbid, pdb_complexes in bound_pdb_complexes.items(): # '6yla', [{'A':'CD','B':'D'},{...},...]
            for pdb_complex in pdb_complexes:
                cmd = "%s -f %s -P %s -P %s -d %s -m %s -o %s -v %s" % (intrvr_parser, pdb_id2path[pdbid], pdb_complex[list(pdb_complex.keys())[0]], pdb_complex[list(pdb_complex.keys())[1]], self.idir, 'ABW', self.pdir, self.verbose)
                if self.verbose in [1,3]:
                    print('Running sbl-misa-generator : %s ' %cmd)
                os.system(cmd)


    ## @}
#######################################################################################
##\sbl_add_package_main_class{Multiple_interface_string_alignment, SBL::Multiple_interface_string_alignment::Residue_mapping ,
##                            Realign homologous chains with a different numbering.,
##                            Compute or read the MSA and compute reindexing of the chains after realignment.
##                       }
class Residue_mapping:

    ## \name Constructions
    ## @{

    ## Default constructor
    def __init__(self, verbose, pdb_id2path, adir):
        self.verbose       = verbose
        self.pdb_id2path   = pdb_id2path
        self.adir          = adir
        self.old2new       = defaultdict(dict) # old2new[chain_name]{old_res_index:new_index}
        self.new2old       = defaultdict(dict) # new2old[chain_name]{new_index:old_res_index}
        self.new_resids    = set([])


    ## @}
    ## \name Basic Statistics
    ## @{
    # Compute mapping from the old index to the new index

    ## Return the original numbering of a chain according to the PDB file
    def get_dic_sequence(self, pdbfile, chain_name):
        p = structure_parser_for_file(pdbfile, QUIET=True)
        structure = p.get_structure('X', pdbfile)
        try:
            chain = structure[0][chain_name]
        except:
            print('Chain %s from %s not found : exiting' % (chain_name, pdbfile) )
            sys.exit()
        res_list = Selection.unfold_entities(chain, 'R')
        old_numbering = {}
        for res in res_list:
            if res.id[0] == ' ': # not an hetero residue:
                try: # If it is a residue of amino acid
                    resname = Polypeptide.index_to_one(Polypeptide.three_to_index(res.get_resname()))
                except: # Otherwise is a nucleic acid
                    resname = res.get_resname()[-1] # '  U' for the uracile, ' DA' for the Deoxyadenosine
                old_numbering[res.id] = resname

        if structure.header.get('has_missing_residues'):
            for replacement in structure.header.get('missing_residues', []):
                if replacement['chain'] == chain_name:
                    try: # If it is a residue of amino acid
                        old_numbering[(' ', replacement['ssseq'], replacement['insertion'])] = Polypeptide.index_to_one(Polypeptide.three_to_index(replacement['res_name']))
                    except: # Otherwise is a nucleic acid
                        old_numbering[(' ', replacement['ssseq'], replacement['insertion'])] = replacement['res_name'][-1] # '  U' for the uracile, ' DA' for the Deoxyadenosine
        # We sort the residue indexes according to their index first, and second to the insertion code
        sorted_res_indexes = sorted(old_numbering.keys())
        old_numbering = {res_index : old_numbering[res_index] for res_index in sorted_res_indexes}
        return old_numbering


    ## Extract the tag\, the pdbid and the chain from the complete chain name
    def process_id(self, chain_name):
        tag, pdbid, chain = "-".join(chain_name.split('-')[:-2]), chain_name.split('-')[-2], chain_name.split('-')[-1]
        return tag, pdbid, chain


    ## Compute the mapping between the original index of each chain and its new index according to the MSA
    def compute_mapping(self, MISA_id):

        # afile is the MSA file in the clustal omega format (other alignment format are possible with BioPython, just change the parameter "clustal" of AlignIO)
        afile = '%s/%s.aln' % (self.adir, MISA_id)
        alignment = AlignIO.read(open(afile), "clustal")

        # Process the record name
        for record in alignment :
            tag, pdbid, chain = self.process_id(record.id)

            # Recover the old numbering = the reference numbering in the PDB file
            pdbfile           = self.pdb_id2path[pdbid.lower()] # Get the path to the PDB file from the PDBID
            old_numbering     = self.get_dic_sequence(pdbfile, chain) # A dic : { reference_index : corresponding AA }
            old_index         = list(old_numbering.keys())

            # Compute the correspondence
            non_zero_resid              = 0 # Count the number of non-zero residue seen in the MSA
            for i, resid in enumerate(record.seq):
                if resid not in ['.','-','_']:

                    # Check the coherence of the sequence in the MSA and in the PDB file
                    try:
                        assert resid == old_numbering[old_index[non_zero_resid]]
                    except:
                        print("Problem for chain %s at position %i : the residue %s doesn't match its counterpart in the alignment file %s at the index %i " % (record.id, old_index[non_zero_resid], afile, i))
                        pass

                    # Record the mapping in both directions : new <=> in the MSA, old <=> in the PDB file
                    self.new2old[record.id][(' ', i, ' ')] = old_index[non_zero_resid]
                    self.old2new[record.id][old_index[non_zero_resid]] = (' ',i, ' ')
                    non_zero_resid += 1
                    self.new_resids.add((' ', i, ' ')) # Maybe unindent
        self.new_resids = sorted(list(self.new_resids))

    # Compute MSA using Clustal Omega

    ## Compute the MSA using Clustal Omega
    def compute_MSA(self, MISA_id, chains_to_map):
        # Requires clustalo to be installed
        # Can be download at http://www.clustal.org/omega/

        # Gather all the sequences to be aligned in a common FASTA file
        self.create_FASTA(MISA_id, chains_to_map)

        # Align them with clustalo
        self.call_to_clustalo(MISA_id)


    ## Create a FASTA file from the sequence of each chain to align
    def create_FASTA(self, MISA_id, chains_to_map): # chains_to_map = [chain_name1, chain_name2,...]
        seq_records = [] # gather the SeqRecord from each chain to align
        for chain_name in chains_to_map: # chain_name = tag-pdbid-chain
            tag, pdbid, chain = self.process_id(chain_name)
            pdbfile           = self.pdb_id2path[pdbid.lower()]
            sequence          = "".join(self.get_dic_sequence(pdbfile, chain).values()) # sequence = "EPPPDEA"
            seq               = Seq(sequence) # Create a Seq object
            seq_r             = SeqRecord(seq, id=chain_name, description = '') # Create a SeqRecord object
            seq_records.append(seq_r)
        fasta_file = "%s/%s.fasta" % (self.adir, MISA_id)
        if os.path.exists(fasta_file): # Erase the precedent version
            os.remove(fasta_file)
        SeqIO.write(seq_records, fasta_file , "fasta")


    ## Call Clustal Omega on the FASTA files from all the chains from the MISA id
    def call_to_clustalo(self, MISA_id):
        # Can be downloaded at http://www.clustal.org/omega/
        clustalo = shutil.which('clustalo')
        if clustalo == None:
            print('Clustalo was not found in your PATH')
        fasta_input_file    = "%s/%s.fasta" % (self.adir, MISA_id)
        clustal_output_file = "%s/%s.aln" % (self.adir, MISA_id)
        if os.path.exists(clustal_output_file):
            os.remove(clustal_output_file)
        cmd                 = "%s -i %s -o %s --auto --outfmt=clu" % (clustalo, fasta_input_file, clustal_output_file)
        os.system(cmd)

    ## @}
#######################################################################################
##\sbl_add_package_main_class{Multiple_interface_string_alignment, SBL::Multiple_interface_string_alignment::Chain_instances,
##                            Contain the chain sequence from every chain of the MISA id.,
##                            Stored in a dictionnary (indexed by chain name) of dictionnaries (indexed by residue id).
##                       }
class Chain_instances:

    ## \name Constructions
    ## @{

    ## Default constructor
    def __init__(self, verbose):
        self.S = defaultdict(dict) # a dict of dict, S[chain_name][k] = k-th residues from the i-th chain. k is a residue.id as in Biopython3 : (' ', X, ' ')
        self.verbose = verbose


    ## Gather the present residues for each chain
    def fill_sequences(self, header, need_MSA, residue_mapping):
        min_id, max_id = header['extreme_indexes'] # extreme_indexes = ( (' ', X, ' '), (' ', Y, ' '))
        for chain_name, pdbfile in header['pdbfile'].items():
            if self.verbose in [1,3]:
                print('get_present_and_missing_res for %s' % chain_name)
            chain_residues = {} # A dic {index:resname} containing only the indexes included in extreme_indexes
            p = structure_parser_for_file(pdbfile, QUIET=True)
            structure = p.get_structure('structure', pdbfile)
            for residue in Selection.unfold_entities(structure[0][header['chain'][chain_name]], 'R'):
                if residue.id[0] == ' ': # Not an hetero residue
                    index = residue.id
                    if need_MSA:
                        index = residue_mapping.old2new[chain_name][index]
                    try:
                        if index >= min_id and index <= max_id :
                            try: # If it is a residue of amino acid
                                chain_residues[index] = Polypeptide.index_to_one(Polypeptide.three_to_index(residue.get_resname())) # present_res_names[(' ', 111, ' ')] = A
                            except: # Otherwise is a nucleic acid
                                chain_residues[index] = residue.get_resname()[-1] # '  U' for the uracile, ' DA' for the Deoxyadenosine
                    except:
                        pdb.set_trace()
            if len(chain_residues.keys()) == 0:
                print('Error for %s' % str(header['name'][chain_name]), ' which is empty, it will create error in the following calculations, please remove it from the ifile')
                sys.exit()

            header['resolution'][chain_name] = structure_resolution(structure, pdbfile)
            if self.verbose in [1,3]:
                print('The present residues in %s are ' % header['chain'][chain_name], chain_residues)
            self.S[chain_name] = chain_residues

        return header

    ## @}
    ## \name Basic Statistics
    ## @{

    ## Convert the indexing from the chain instances from the original numbering to the new numbering
    def apply_mapping(self, residue_mapping):
        for chain_name in self.S.keys():
            new_chain_residues = {} # {new_index:res_name}
            if self.verbose in [1,3]:
                print('map sequence index for %s' % chain_name)
            for old_res_index in self.S[chain_name].keys():
                try: # If the residue will be displayed, i.e. is part of old2new
                    new_chain_residues[residue_mapping.old2new[chain_name][old_res_index]] = self.S[chain_name][old_res_index]
                except: # Otherwise we don't keep it
                    pass
            self.S[chain_name] = new_chain_residues

    ## @}

#######################################################################################
##\sbl_add_package_main_class{Multiple_interface_string_alignment, SBL::Multiple_interface_string_alignment::Interface_oneside ,
##                            Contain the portion of each chain of the MISA which is at the interface.,
##                            Stored in a dictionnary (indexed by chain name) of dictionnaries (indexed by residue id)\, which takes the value None if the residue is not part of the interface.
##                       }
class Interface_oneside:

    ## \name Constructions
    ## @{

    ## Default constructor
    def __init__(self, pdir, verbose):
        self.pdir                      = pdir # Directory containing the output of the parsing of intervor
        self.I                         = defaultdict(dict) # Dict of dict I[chain_name][k] = One-letter code for the k-th amino acid from chain, if it is part of the interface, None otherwise
        self.extreme_indexes_per_chain = {} # extreme_indexes_per_chain[chain_name] = (min_idx, max_idx) : extreme indexes of the interface, in original numbering
        self.verbose                   = verbose

    #  Extract interface and extreme indexes

    ## Extract the interface of one chain and record the extreme indexes of its interface for display purpose
    #res_names = ['K', 'D', 'V', 'I', ...]
    # res_index = [(' ', 384, ' '), (' ', 387, ' '), (' ', 398, ' '), (' ', 399, ' '), ...]
    def compute_interface(self, pdbid, chain, chain_name):
        res_index, res_names = self.extract_interface(pdbid, chain)
        for index, old_res_index in enumerate(res_index) :
            self.I[chain_name][old_res_index] = res_names[index] # The index will be updated later
        if not res_index:
            return
        self.extreme_indexes_per_chain[chain_name] = (
            min(res_index, key=lambda old_res_index: (old_res_index[1], old_res_index[2])),
            max(res_index, key=lambda old_res_index: (old_res_index[1], old_res_index[2])),
        )


    ## Extract the interface of one chain, e.g. from the file 2ajf_E_interface_code.txt
    #    ....:....|....:....|....:....|....:....|....:....|
    #323 --------------------------------------------------    372
    #373 -----------K--D----------VI--Y-----------------R--    422
    #423 ---S---Y---Y-YL----------------F-PD------P-LN-Y---    472
    #473 NDYG-Y-TTGI-YQ----------    496
    #(323, 496)
    def extract_interface(self, pdbid, chain):
        # "%s/%s_%s_interface_code.txt" %(self.pdir, pdbid, chain)
        ifn = f"{self.pdir}/{pdbid}_{chain}_interface_code.txt"
        res_index_from_file = self.extract_interface_resids(pdbid, chain)
        with open(ifn, 'r') as icfile:
            lines = icfile.readlines()
            # Parse the new format
            interface_sequence = ""
            res_index_from_code = []

            for line in lines:
                line = line.strip()

                # Skip header line and empty lines
                if line.startswith('|') or not line or line.startswith('('):
                    continue

                # Parse lines with format: "start_num sequence end_num"
                parts = line.split()
                if len(parts) >= 3:
                    sequence_part = parts[1] # in-between the numbers
                    interface_sequence += sequence_part

                    try:
                        start_num = int(parts[0])
                        end_num = int(parts[2])

                        # Generate residue indices for this line
                        current_pos = start_num
                        for char in sequence_part:
                            if char != '-':  # Only record positions with actual residues
                                res_index_from_code.append((' ', current_pos, ' '))
                            current_pos += 1

                    except (ValueError, IndexError):
                        continue

            # Clean up the sequence and extract residue names
            #res_names = ['K', 'D', 'V', 'I', ...]
            # res_index = [(' ', 384, ' '), (' ', 387, ' '), (' ', 398, ' '), (' ', 399, ' '), ...]
            interface_sequence = re.sub("-", "", interface_sequence)
            res_names = list(interface_sequence)
            res_names = [res_name for res_name in res_names if res_name.isalpha()]

        if len(res_index_from_file) == len(res_names):
            res_index = res_index_from_file
        else:
            res_index = res_index_from_code

        # Ensure we have matching lengths
        try:
            assert len(res_index) == len(res_names)
        except:
            print('The parsing of the intervor output has failed : len(res_index) = %i, len(res_names) = %i' % (len(res_index), len(res_names)))
            print('Interface sequence:', interface_sequence)
            print('First few res_index:', res_index[:10] if res_index else 'Empty')
            print('First few res_names:', res_names[:10] if res_names else 'Empty')
            sys.exit()

        return res_index, res_names

    def extract_interface_resids(self, pdbid, chain):
        ifn = f"{self.pdir}/{pdbid}_{chain}_interface_resids.txt"
        try:
            with open(ifn, 'r') as irfile:
                return [
                    Resid_with_ic.parse(token).as_biopython_id()
                    for token in irfile.read().split()
                ]
        except FileNotFoundError:
            return []


    ## @}
    ## \name Basic Statistics
    ## @{

    ## Return the min and max index according to the old numbering
    def get_raw_extreme_indexes(self):
        all_min_indexes, all_max_indexes = list(zip(*self.extreme_indexes_per_chain.values()))
        return min(all_min_indexes), max(all_max_indexes)

    # Apply the reindexing of the chain to the Interface oneside

    ## Return the min and max index according to the new numbering
    def get_mapped_extreme_indexes(self, residue_mapping):
        all_min_indexes, all_max_indexes = [], [] # List containing all the min (resp. max) indexes in the maped form
        for chain_name, extreme_indexes in self.extreme_indexes_per_chain.items():
            all_min_indexes.append(residue_mapping.old2new[chain_name][extreme_indexes[0]])
            all_max_indexes.append(residue_mapping.old2new[chain_name][extreme_indexes[1]])
        return min(all_min_indexes), max(all_max_indexes)


    ## Convert the indexing from the Interface Oneside from the original numbering to the new numbering
    def apply_mapping(self, residue_mapping):
        for chain_name in self.I.keys():
            new_interface = {} # {new_index:res_name}
            if self.verbose in [1,3]:
                print('map interface index for %s' % chain_name)
            for old_res_index in self.I[chain_name].keys():
                new_interface[residue_mapping.old2new[chain_name][old_res_index]] = self.I[chain_name][old_res_index]
            self.I[chain_name] = new_interface

    ## @}

#######################################################################################
##\sbl_add_package_main_class{Multiple_interface_string_alignment, SBL::Multiple_interface_string_alignment::Interface_strings ,
##                            Contain the character string of each chain of one MISA.,
##                            Stored in a dictionnary (indexed by chain name) of dictionnaries (indexed by residue id)\, which contains the characters to be displayed at each position
##                       }
class Interface_strings:

    ## \name Constructions
    ## @{

    ## Default constructor
    def __init__(self, verbose):
        self.i_string = defaultdict(dict) # Dict of dict i_string[chain_name][k] = One-letter code for the amino acid if the k-th amino acids from the chain i is part of the interface, dash otherwise
        self.verbose  = verbose

    ## @}
    ## \name Internal Methods
    ## @{

    ## Test the identity in the display of two chains
    def is_equal(self, chain_name_1, chain_name_2):
        for old_res_index in self.i_string[chain_name_1].keys():
            if self.i_string[chain_name_1][old_res_index] != self.i_string[chain_name_2][old_res_index]:
                return False
        return True

    ## @}

#######################################################################################
##\sbl_add_package_main_class{Multiple_interface_string_alignment, SBL::Multiple_interface_string_alignment::Interface_pool ,
##                            Contain the consensus interface.,
##                            Gather all the amino acids at the interface and retains the most frequent.
##                       }
class Interface_pool:

    ## \name Constructions
    ## @{

    ## Default constructor
    def __init__(self, verbose):
        self.P       = {} # dictionary containing the consensus interface : for each k part of the interface index, P[k] returns the one letter code of the most frequent residue at this position (and in case of tie, the first in alphabetical ordering)
        self.verbose = verbose

    ## Record the occurence of the different resnames at each position of the interface and retains only the most frequent to get a consensus interface
    def compute_consensus_interface(self, interface_oneside, residue_mapping):
        aa_occurence = defaultdict(list) # record the occurence of the different resnames at each position of the interface
        for chain_name, I_chain in interface_oneside.I.items():
            for new_res_index, resname in I_chain.items():
                aa_occurence[new_res_index].append(resname)
        for new_res_index in aa_occurence.keys(): # We record only the most frequent aa
            aminoacids = sorted(list(set(aa_occurence[new_res_index]))) # Sorted by alphabetical order
            self.P[new_res_index] = max(aminoacids, key=aa_occurence[new_res_index].count) # The most common aa at this position (and the first one by alphabetical order in case of tie)


    ## @}

#######################################################################################
##\sbl_add_package_main_class{Multiple_interface_string_alignment, SBL::Multiple_interface_string_alignment::MISA ,
##                            Main class which compute and store the MISA.,
##                            Collection of Chain Instances\, Interface Strings\, Interface Pool and Interface Oneside.
##                       }
class MISA:

    # Initialization of the MISA which updates the different fields whenever a new chain is added

    ## \name Constructions
    ## @{

    ## Default constructor
    def __init__(self, MISA_id, prefix, verbose, pdir, odir, adir, need_MSA, pdb_id2path, windows=None):

        self.initialize_header(MISA_id, prefix, windows) # self.header = dict containing global informations, such as the MISA_id
        self.chain_instances           = Chain_instances(verbose)
        self.interface_oneside         = Interface_oneside(pdir, verbose)
        self.interface_string          = Interface_strings(verbose)
        self.interface_pool            = Interface_pool(verbose)

        self.need_MSA                  = need_MSA # (bool) if we have to compute a MSA on the chains
        self.residue_mapping           = Residue_mapping(verbose, pdb_id2path, adir)
        self.odir                      = odir # Output directory
        self.verbose                   = verbose # Verbosity (int) between 0 and 3

        self.coloring_value            = defaultdict(dict) # A list of dict, one for each chain, containing the coloring value (numerical). Completed during the coloring.


    ## The header contains all the metadata of the chains
    def initialize_header(self, MISA_id, prefix, windows):
       # Global information concerning all the chains
        self.header                    = defaultdict(dict)
        self.header['name']            = []
        self.header['MISA_id']         = MISA_id # 'rbd_0'
        self.header['prefix']          = prefix # Prefix for the output filenames
        self.header['windows']         = windows # [] or [(min_idx, max_idx), ...]
        self.header['extreme_indexes'] = [(' ', float('inf'), ' ') , (' ', float('-inf'), ' ')] # min_id and max_id among all the chains from the MISA. Computed later.


    ## Update the header and the Interface Oneside
    def add_chain(self, spec, bound_status, pdbid, pdbfile):
        self.update_header(bound_status, pdbid, spec, pdbfile)
        chain_name = self.header['name'][-1]
        if bound_status: # If the chain is bound, it has an interface
            self.interface_oneside.compute_interface(pdbid, spec[1], chain_name) # spec[1] = chain name ('E')


    ## Add the metadata of the chain to the header
    def update_header(self, bound_status, pdbid, spec, pdbfile):
        # Specific values for each chain
        chain_name = "%s-%s-%s" %(spec[3], pdbid, spec[1])
        self.header['name'].append(chain_name)

        self.header['bound'][chain_name] = bound_status # A flag to record if the structure is bound : default = No
        self.header['pdbid'][chain_name] = pdbid # '6yla'
        self.header['pdbfile'][chain_name] = pdbfile
        self.header['chain'][chain_name] = spec[1]
        self.header['tag'][chain_name] = spec[3]
        self.header['resolution'][chain_name] = 0.0 # in Angstrom : initialized later


    ## Record the extreme resids at the interface among all the chains of the MISA
    def update_extreme_indexes(self, min_id, max_id):
        if self.header['extreme_indexes'][0] > min_id:
            self.header['extreme_indexes'][0] = min_id
            if self.verbose in [1, 3]:
                print('new min index for %s' % self.header['name'][-1], min_id)
        if self.header['extreme_indexes'][1] < max_id:
            self.header['extreme_indexes'][1] = max_id
            if self.verbose in [1, 3]:
                print('new max index for %s' % self.header['name'][-1], max_id)

    ## @}
    ## \name Internal Methods
    ## @{

    ## Compute the extreme indexes which are the minimum from the minimum index of each chain and the maximum of the maximum index of each chain
    def apply_windows(self):
        if self.header['windows'] != None:
        #if len(self.header['windows']) == 0:
            if self.verbose in [1,3]:
                print('windows found for %s' % self.header['MISA_id'], self.header['windows'])
            all_min_indexes, all_max_indexes = list(zip(*self.header['windows'])) # Zip allow to gather all the min (resp. max) indexes from self.window in a single tuple
            #self.header['extreme_indexes'] = [(' ', min(all_min_indexes), ' ') , (' ', max(all_max_indexes), ' ')]
            self.header['extreme_indexes'] = [min(all_min_indexes) , max(all_max_indexes)] # If need_MSA, these indexes correspond to the indexes in the maping, otherwise, they correspond to the indexes before maping
        else:
            if self.verbose in [1,3]:
                print('no windows found for %s' % self.header['MISA_id'])
            # The extreme indexes are used to display the interface : it doesn't make any sense to consider unbound structures to define it
            if bound_status:
                self.header['extreme_indexes'][0], self.header['extreme_indexes'][1] = self.interface_oneside.get_extreme_indexes()
            self.header['windows'] = [(self.header['extreme_indexes'][0], self.header['extreme_indexes'][1])] # If no restriction on the display of the residues, we print from the min index up to the max index


    ## Remove one chain by its name from the MISA
    def remove_chain_from_MISA(self, chain_name):
        if self.verbose in [1, 3]:
            print('removing chain_name %s' % str(chain_name))

        # Check that the chain does exists
        try:
            assert chain_name in self.header['name']
            self.header['name'].remove(chain_name)
        except:
            print("%s not in MISA %s" % (chain_name, self.header['MISA_id']))
            pdb.set_trace()
            return

        # Gather all the dictionnaries containing the chain to be removed
        all_dic_of_chains = [self.chain_instances.S, self.interface_oneside.I, self.interface_string.i_string]
        for key in self.header.keys():
            if key not in ['name','MISA_id', 'windows', 'extreme_indexes', 'prefix']:
                all_dic_of_chains.append(self.header[key])

        # Remove the chain
        for dic_of_chains in all_dic_of_chains:
            try:
                dic_of_chains.pop(chain_name)
            except:
                pdb.set_trace()

    ## Compute what character to display at each position of each Istring
    def create_one_istring(self, chain_name):
        chain_istring = {'italic':[]} # A dictionnary containing on one hand the list of the italicized residues (at the index 'italic'), and the html_string associated to each residue, indexed by their residue-index in the cristal
        if self.verbose in [1,3]:
            print('create i-string representation for %s' % chain_name)
        for new_res_index in self.residue_mapping.new_resids:
            # <=> If the residue does exist for a realigned chain

            # If the residue is part of the consensus interface :
            if new_res_index in self.interface_pool.P.keys():
                consensus_resname = self.interface_pool.P[new_res_index]

                # If the residue is present in the cristal
                if new_res_index in self.chain_instances.S[chain_name].keys():
                    cristal_resname  = self.chain_instances.S[chain_name][new_res_index]

                    # If it corresponds to the consensus residue, we display it in uppercase
                    if cristal_resname == consensus_resname:
                        chain_istring[new_res_index] = cristal_resname.upper()

                    # Otherwise we display it in lowercase
                    else :
                        chain_istring[new_res_index] = cristal_resname.lower()

                    # If the residue is not part of the cristal interface, we display it italicized
                    # Since the <i> tag must surround the color tag, added later, we simply store the list of residues to italicize
                    if new_res_index not in self.interface_oneside.I[chain_name].keys():
                        chain_istring['italic'].append(new_res_index)
                else:
                    chain_istring[new_res_index] = '*'
            # If the residue is not part of the consensus interface :
            else:
                # If the residue does exist, we use a '-' dash
                if new_res_index in self.chain_instances.S[chain_name].keys():
                    chain_istring[new_res_index] = '-'
                # Otherwise, we use a '_' for a missing residue
                else:
                    chain_istring[new_res_index] = '_'

        self.interface_string.i_string[chain_name] = chain_istring


    ## In the absence of an MSA\, trivial alignment is applied so that the same operating pipeline can be applied in both cases (with and without MSA)
    def compute_mapping_no_MSA(self):
        for chain_name in self.header['name']:
            present_resids = []
            for res_index in self.chain_instances.S[chain_name].keys():
                for windows_tuple in self.header['windows']:
                    if res_index >= windows_tuple[0] and res_index <= windows_tuple[1]:
                        present_resids.append(res_index)
                        self.residue_mapping.new_resids.add(res_index)
            self.residue_mapping.old2new[chain_name] = dict(zip(present_resids, present_resids))
            self.residue_mapping.new2old[chain_name] = dict(zip(present_resids, present_resids))
        self.residue_mapping.new_resids = sorted(list(self.residue_mapping.new_resids))


    ## Computes the mapping for each chain between the index of its residues in the MSA and the index in the PDB file
    def compute_mapping_MSA(self):
        self.residue_mapping.compute_MSA(self.header['MISA_id'], self.header['name'])
        self.residue_mapping.compute_mapping(self.header['MISA_id'])


    ## For sequences that do not require a MSA\, we map the windows to the new numbering and thus taking into account the insertion codes
    def map_windows_no_MSA(self):
        chain_name  = self.header['name'][0] # All the chains have the same numbering
        new_windows = []
        for windows_tuple in self.header['windows']:
            try:
                new_windows_tuple = (self.residue_mapping.old2new[chain_name][windows_tuple[0]], self.residue_mapping.old2new[chain_name][windows_tuple[1]])
            except:
                pdb.set_trace()
            new_windows.append(new_windows_tuple)
        self.header['windows'] = new_windows


    ## Filter the residues to be displayed\, to only keep the residues included in a windows or if no windows was provided\, those included in the extreme indexes of the interface
    def apply_windows(self):
        if self.header['windows'] != None:
            if self.verbose in [1,3]:
                print('windows found for %s' % self.header['MISA_id'], self.header['windows'])
            all_min_indexes, all_max_indexes = list(zip(*self.header['windows'])) # Zip allow to gather all the min (resp. max) indexes from self.window in a single tuple
            if self.need_MSA:
                self.header['extreme_indexes'] = [min(all_min_indexes) , max(all_max_indexes)] # Correspond to the indexes after mapping
            else:
                self.header['extreme_indexes'] = [min(all_min_indexes) , max(all_max_indexes)] # Correspond to the indexes before mapping

        else:
            if self.verbose in [1,3]:
                print('no windows found for %s' % self.header['MISA_id'])

            if self.need_MSA:
                self.header['extreme_indexes'][0], self.header['extreme_indexes'][1] = self.interface_oneside.get_mapped_extreme_indexes(self.residue_mapping)
            else:
                self.header['extreme_indexes'][0], self.header['extreme_indexes'][1] = self.interface_oneside.get_raw_extreme_indexes()

            self.header['windows'] = [(self.header['extreme_indexes'][0], self.header['extreme_indexes'][1])] # If no restriction on the display of the residues, we print from the min index up to the max index


    ## Handle the call to the Istring constructor for each chain
    def create_all_istring(self):
        for chain_name in self.header['name']:
            self.create_one_istring(chain_name)


    ## Record the interface of every chain in a text file
    def record_interfaces(self):
        for chain_name in self.header['name']:
            chain_label = "%s-%s" %(self.header['pdbid'][chain_name], self.header['chain'][chain_name])
            raw_data_dir = "%s/raw-data" % self.odir
            interface_resids = sorted(self.interface_oneside.I[chain_name].keys(), key=residue_sort_key)

            with open(os.path.join(raw_data_dir, "%s-interface.pkl" % chain_label), 'wb') as interface_file:
                pickle.dump(interface_resids, interface_file)

            with open(os.path.join(raw_data_dir, "%s-interface.txt" % chain_label), 'w') as interface_file:
                interface_file.write("%s\n" % chain_label)
                for resid in interface_resids:
                    interface_file.write("%s%s\n" %(self.interface_oneside.I[chain_name][resid], residue_id_to_string(resid)))

            with open(os.path.join(raw_data_dir, "%s-residues-names.pkl" % chain_label), 'wb') as residues_names_file:
                pickle.dump(self.interface_oneside.I[chain_name], residues_names_file)

            with open(os.path.join(raw_data_dir, "%s-residues-names.txt" % chain_label), 'w') as residues_names_file:
                residues_names_file.write("%s\n" % chain_label)
                for resid in interface_resids:
                    residues_names_file.write("%s%s\n" %(self.interface_oneside.I[chain_name][resid], residue_id_to_string(resid)))


    ## Main function which processes the MISA
    def process(self):
        # Control that there is at least one bound chain
        if self.need_MSA:
            self.compute_mapping_MSA()
        self.apply_windows()
        self.chain_instances.fill_sequences(self.header, self.need_MSA, self.residue_mapping)
        if not self.need_MSA:
            self.compute_mapping_no_MSA()

        self.record_interfaces()
        self.interface_oneside.apply_mapping(self.residue_mapping)
        self.interface_pool.compute_consensus_interface(self.interface_oneside, self.residue_mapping) # Extract the consensus interface
        self.create_all_istring()


    ## @}

########################################################################################
##\sbl_add_package_main_class{Multiple_interface_string_alignment, SBL::Multiple_interface_string_alignment::MISA_constructor ,
##                            Construct and process all the MISAs.,
##                            Gather the different chains by MISA id and run the processing of each of them.
##                       }
class MISA_constructor:
    ## \name Constructions
    ## @{

    ## Default constructor
    def __init__(self, pdir, idir, odir, adir, verbose, prefix,to_align, file_specs, bound_pdb_complexes, pdb_id2path, windows):
        self.pdir, self.idir, self.odir, self.adir = pdir, idir, odir, adir
        self.verbose                    = verbose
        self.prefix                     = prefix
        self.to_align                = to_align  # ['rbd', 'ace2'...] list with the MISA_id requiring an alignment because for each of them, the chains composing it don't share the same numbering. If it's empty, we replace it by an empty list.
        self.file_specs                 = file_specs
        self.bound_pdb_complexes        = bound_pdb_complexes
        self.pdb_id2path                = pdb_id2path # pdb_id2path['6lzg'] = '../data/pdb-data/6lzg.pdb'
        self.windows                    = windows # windows['rbd'] = (410, 503)
        self.all_MISA                   = {} # all_MISA['A1'] = MISA_id_group_processor('A1') To record all the MISA_id_group_processor : allow to gather pdb_complex structure by same chain_ID
        self.all_MISA_ids               = [] # ['rbd', 'ace2']

    ## @}
    ## \name Internal methods
    ## @{

    ## Gather all the chain by the relevant MISA id
    def gather_chains_by_MISA_id(self):
        for (pdbid, bound_status), list_spec in self.file_specs.items():
            if bound_status == 'b':
                bound_status = True
            else:
                bound_status = False
            for spec in list_spec:
                MISA_id = spec[4] # To check
                if MISA_id not in self.all_MISA.keys(): # First time this MISA_id is encountered

                    # If the chains of this MISA need a MSA
                    need_MSA = False
                    if MISA_id in self.to_align:
                        need_MSA = True

                    if MISA_id in self.windows.keys(): # If a windows was provided for the MISA_id
                        self.all_MISA[MISA_id] = MISA(MISA_id, self.prefix, self.verbose, self.pdir, self.odir, self.adir, need_MSA, self.pdb_id2path, self.windows[MISA_id])
                    else:
                        self.all_MISA[MISA_id] = MISA(MISA_id, self.prefix, self.verbose, self.pdir, self.odir, self.adir, need_MSA, self.pdb_id2path, None)
                self.all_MISA[MISA_id].add_chain(spec, bound_status, pdbid, self.pdb_id2path[pdbid])


    ## Iterate over the MISA to run the processing
    def run(self):
        self.gather_chains_by_MISA_id()
        for MISA in self.all_MISA.values():
            MISA.process()
        return self.all_MISA

    ## @}
