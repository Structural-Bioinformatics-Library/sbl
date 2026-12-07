# import warnings
# from Bio import BiopythonExperimentalWarning
# with warnings.catch_warnings():
#     warnings.simplefilter('ignore', BiopythonExperimentalWarning)
#     from Bio import SearchIO
#     from Bio.PDB.PDBParser import PDBParser

#     from Bio import PDB
#     from Bio.PDB import PDBIO
#     from Bio import SeqIO
# import warnings

import sys
import re
import pdb
import os.path
import matplotlib.pyplot as plt

import numpy as np
from scipy.spatial.distance import pdist, squareform
import requests

from Bio import SearchIO
from Bio import SeqIO
from Bio.PDB.Polypeptide import PPBuilder

from Bio.Data import IUPACData
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from Bio.SeqUtils import seq1

from SBL.SBL_PDB_toolbox_base import *


# NB: return (stretches, gaps_sizes)
def get_stretches_and_gaps_sizes(resids):
    stretches = []
    gaps_sizes = []
    start = resids[0]
    end = start
    for i in range(1, len(resids)):
        if resids[i] == end + 1:
            end = resids[i]
        else:
            stretches.append((start, end))
            start = resids[i]
            end = start
    stretches.append((start, end))

    # now count the number of missing resids
    for i in range(0, len(stretches)-1):
        sti = stretches[i]; stip1 = stretches[i+1]
        gaps_sizes.append( stip1[0]-1-(sti[1]+1)+1 )

    return (stretches, gaps_sizes)


#examples = [    "[ 1x18: ['F', 'G', 'H']",     "[1vf: AB C 'D']",     "[xyz: A,BC  DEF,'GHI']" ]
# return: ['F', 'G', 'H'] ['AB', 'C', 'D'] ['A', 'BC', 'DEF', 'GHI']
def extract_letter_groups_in_line(line):
    # Keep only the part after the first colon
    try:
        _, text = line.split(":", 1)
    except ValueError:
        return []

    # Find sequences of letters
    return re.findall(r"[A-Za-z]+", text)

def parse_pdb_chains_in_line(line):
    """
    Parse lines such as:
        [ 1cpb: ['A', 'B'] ]
        [1vf: AB C 'D']
        [ 1x18: ['F', 'G', 'H']
        [1abc]
        [ 2xyz ]

    Returns:
        (pdbid, chains)

    Examples:
        ('1cpb', ['A', 'B'])
        ('1vf', ['AB', 'C', 'D'])
        ('1abc', [])
        ('2xyz', [])
    """
    #m = re.search(r'\[\s*([A-Za-z0-9]+)(?:\s*:(.*))?', line)
    m = re.match(r'^\[?\s*([A-Za-z0-9]+)\s*(?::(.*))?\]?\s*$', line)
    if not m:
        raise ValueError(f"Cannot parse line: {line!r}")

    pdbid = m.group(1)
    remainder = m.group(2)
    chains = re.findall(r'[A-Za-z]+', remainder) if remainder else []
    return pdbid, chains


# Class PDB_chain_info_in_model
#i################################################################################
#i################################################################################
##\sbl_add_package_main_class{sbl-package-name, SBL::MyModule-ie-filename::My_class ,
##  Long: this class bla bla, and also bla bla
##  Short: this class bla bla, and also bla bla
##
## }
#i################################################################################

amino_acid_bonds = {
    "ALA": [("N", "CA"), ("CA", "C"), ("C", "O"), ("CA", "CB")],
    "ARG": [("N", "CA"), ("CA", "C"), ("C", "O"), ("CA", "CB"), ("CB", "CG"),
            ("CG", "CD"), ("CD", "NE"), ("NE", "CZ"), ("CZ", "NH1"), ("CZ", "NH2")],
    "ASN": [("N", "CA"), ("CA", "C"), ("C", "O"), ("CA", "CB"), ("CB", "CG"),
            ("CG", "OD1"), ("CG", "ND2")],
    "ASP": [("N", "CA"), ("CA", "C"), ("C", "O"), ("CA", "CB"), ("CB", "CG"),
            ("CG", "OD1"), ("CG", "OD2")],
    "CYS": [("N", "CA"), ("CA", "C"), ("C", "O"), ("CA", "CB"), ("CB", "SG")],
    "GLN": [("N", "CA"), ("CA", "C"), ("C", "O"), ("CA", "CB"), ("CB", "CG"),
            ("CG", "CD"), ("CD", "OE1"), ("CD", "NE2")],
    "GLU": [("N", "CA"), ("CA", "C"), ("C", "O"), ("CA", "CB"), ("CB", "CG"),
            ("CG", "CD"), ("CD", "OE1"), ("CD", "OE2")],
    "GLY": [("N", "CA"), ("CA", "C"), ("C", "O")],
    "HIS": [("N", "CA"), ("CA", "C"), ("C", "O"), ("CA", "CB"), ("CB", "CG"),
            ("CG", "ND1"), ("ND1", "CE1"), ("CE1", "NE2"), ("NE2", "CD2"), ("CD2", "CG")],
    "ILE": [("N", "CA"), ("CA", "C"), ("C", "O"), ("CA", "CB"), ("CB", "CG1"),
            ("CB", "CG2"), ("CG1", "CD1")],
    "LEU": [("N", "CA"), ("CA", "C"), ("C", "O"), ("CA", "CB"), ("CB", "CG"),
            ("CG", "CD1"), ("CG", "CD2")],
    "LYS": [("N", "CA"), ("CA", "C"), ("C", "O"), ("CA", "CB"), ("CB", "CG"),
            ("CG", "CD"), ("CD", "CE"), ("CE", "NZ")],
    "MET": [("N", "CA"), ("CA", "C"), ("C", "O"), ("CA", "CB"), ("CB", "CG"),
            ("CG", "SD"), ("SD", "CE")],
    "PHE": [("N", "CA"), ("CA", "C"), ("C", "O"), ("CA", "CB"), ("CB", "CG"),
            ("CG", "CD1"), ("CD1", "CE1"), ("CE1", "CZ"), ("CZ", "CE2"),
            ("CE2", "CD2"), ("CD2", "CG")],
    "PRO": [("N", "CA"), ("CA", "C"), ("C", "O"), ("CA", "CB"), ("CB", "CG"),
            ("CG", "CD"), ("CD", "N")],
    "SER": [("N", "CA"), ("CA", "C"), ("C", "O"), ("CA", "CB"), ("CB", "OG")],
    "THR": [("N", "CA"), ("CA", "C"), ("C", "O"), ("CA", "CB"), ("CB", "OG1"),
            ("CB", "CG2")],
    "TRP": [("N", "CA"), ("CA", "C"), ("C", "O"), ("CA", "CB"), ("CB", "CG"),
            ("CG", "CD1"), ("CD1", "NE1"), ("NE1", "CE2"), ("CE2", "CD2"),
            ("CD2", "CE3"), ("CE3", "CZ3"), ("CZ3", "CH2"), ("CH2", "CZ2"),
            ("CZ2", "CE2")],
    "TYR": [("N", "CA"), ("CA", "C"), ("C", "O"), ("CA", "CB"), ("CB", "CG"),
            ("CG", "CD1"), ("CD1", "CE1"), ("CE1", "CZ"), ("CZ", "OH"),
            ("CZ", "CE2"), ("CE2", "CD2"), ("CD2", "CG")],
    "VAL": [("N", "CA"), ("CA", "C"), ("C", "O"), ("CA", "CB"), ("CB", "CG1"),
            ("CB", "CG2")]
}

## Class aggregating info on a chain in a model
class PDB_chain_info_in_model:
    def __init__(self, fpath_pdb, model_index, chainid, res):
        self.fpath_pdb = fpath_pdb
        self.resolution = res
        self.pdbid = os.path.basename(fpath_pdb)

        self.model_index = model_index
        self.chainid = chainid

        self.seq = None
        self.seq_from_struct = None # set only of SeqIO omde
        self.primary_seq_mode = None # SeqIO or SeqFromStruct
        self.num_aa_in_seq = None

        # List of record = (resname, rid, ic)
        self.residues_full_desc = None
        self.num_non_aa_res = 0 # num aa

    def increment_non_aa_res(self):
        self.num_non_aa_res += 1

    def set_seq_info(self, seq):
        self.seq = seq
        self.num_aa_in_seq = len(seq)

    def set_struct_info(self, primary_sequence_mode, residues_full_desc, res_with_incomplete_backbone):
        self.primary_seq_mode = primary_sequence_mode
        self.residues_full_desc = residues_full_desc
        self.residues_with_incomplete_backbone = res_with_incomplete_backbone

    def get_resids_set(self):
        return set([t[1] for t in self.residues_full_desc])

    def get_resids_with_ic(self):
        pairs  = [(t[1],t[2]) for t in self.residues_full_desc if t[2]!=' ']
        return sorted(pairs, key=lambda x: (x[0], x[1]))

    # self.primary_seq_mode = None # SeqIO
    def set_seq_from_struct(self):
        protein_letters_3to1 = {value.upper(): key for key, value in IUPACData.protein_letters_1to3.items()}
        letters = [ protein_letters_3to1.get(r[0].upper(), "X") for r in self.residues_full_desc]
        self.seq_from_struct = ''.join(letters)

    def dump(self, seq_range=None, with_aa=False, min_resolution=None):
        num_aa_in_struct = len(self.residues_full_desc)
        resids = [t[1] for t in self.residues_full_desc] # triple is (hetero_flag, residue_number, insertion_code)
        resid_min = min(resids); resid_max = max(resids); resid_span = resid_max-resid_min+1
        ins_codes = set( [t[0] for t in self.residues_full_desc] )

        if self.primary_seq_mode == "SeqIO":
            self.set_seq_from_struct()

        res_ok = True if min_resolution is None else self.resolution<min_resolution
        msg = f"\n=== pdbid:{self.pdbid} chainid:{self.chainid} resolution:{self.resolution}/HighRes:{res_ok} model idx:{self.model_index}  \
        seq_mode={self.primary_seq_mode} aa_in_primary_seq:{self.num_aa_in_seq} \
        resid_min:{resid_min} resid_max:{resid_max} resid_span:{resid_span}  aa_in_struct:{num_aa_in_struct} potential gaps:{self.num_aa_in_seq-num_aa_in_struct} num_non_aa_residues:{self.num_non_aa_res}"
        print(msg)

        if seq_range is None:
            print(f"({self.primary_seq_mode}) length:{len(self.seq)} seq:{self.seq}")
            if self.seq_from_struct is not None:
                print(f"(SeqFromStruct) length:{len(self.seq_from_struct)} seq:{self.seq_from_struct}")
        else:
            print(f"({self.primary_seq_mode}) length:{len(self.seq)} seq_range:{self.seq[seq_range[0] : seq_range[-1]]}")

        if with_aa:
            print(sorted(self.resids_set))

        if len(self.residues_with_incomplete_backbone)>0:
            print("\nWARNING: residues with incomplete backbone N CA or C:")
            print(self.residues_with_incomplete_backbone)

        ic = self.get_resids_with_ic()
        if len(ic)>0:
            print("\nWARNING: residues with insertion codes:")
            print(ic)

        resids_alone = sorted(self.get_resids_set())
        (stretches, gaps_sizes) = get_stretches_and_gaps_sizes(resids_alone)
        if len(stretches)>1:
            msg = "\nWARNING: %d stretches in resids:" % len(stretches)
            print(msg)
            print(stretches)
            print("Size of gaps:", gaps_sizes)
            print("Missing residues in gaps:", sum(gaps_sizes))
            tot = resid_span-sum(gaps_sizes) + len(ic)
            print(f"aa_in_struct_expected is resids_span-gaps+num_insertion_codes: {resid_span}-{sum(gaps_sizes)}+{len(ic)} = {tot}")



# Class SBL_PDB_toolbox
#i################################################################################
class SBL_PDB_toolbox:

    @staticmethod
    def get_protein_atoms_in_chain(chain):
        atoms = []
        for res in chain:
            if PDB.is_aa(res):
                for atom in res:
                    if atom.element != 'H':
                        atoms.append(atom)
        return atoms

    @staticmethod
    def is_residue_backbone_complete(res):
        N=False; CA=False; C=False
        for atom in res:
            if atom.name == "N":
                N=True
            elif atom.name == "CA":
                CA=True
            elif atom.name == "C":
                C=True
        return N and CA and C



    # https://biopython.org/docs/1.75/api/Bio.SeqRecord.html
    @staticmethod
    def build_chain_seq_primary(chain):
        # work with upper cases only
        protein_letters_3to1 = {value.upper(): key for key, value in IUPACData.protein_letters_1to3.items()}

        residues = []
        for res in chain:
            if PDB.is_aa(res):
                three = res.get_resname();
                one = protein_letters_3to1.get(three.upper(), "X")
                assert( one != 'X')
                residues.append(one)
        seq = ''.join(residues)
        return seq

    @staticmethod
    def build_chain_seq_record(chain):
        seq = SBL_PDB_toolbox.build_chain_seq_primary(chain)
        # https://biopython.org/docs/1.75/api/Bio.SeqRecord.html#
        # IUPACData.protein
        record = SeqRecord(Seq(seq,  None), id="pipo", name="NA", description="AF prediction")
        return record

    @staticmethod
    def get_pdbid(pdb_fpath):
        return re.sub(".pdb", "", os.path.split(pdb_fpath)[1])

    # Bio.pairwise2 doest not produce a Seqres and we cannot use
    # AlignIO.write(alignments,  ofname, "fasta")
    # Solution from: https://github.com/biopython/biopython/issues/1729
    @staticmethod
    def save_pairwise2_alignment(odir, ali, pdbfpath1, chainid1, pdbfpath2, chainid2):
        pdbid1 = SBL_PDB_toolbox.get_pdbid(pdbfpath1)
        pdbid2 = SBL_PDB_toolbox.get_pdbid(pdbfpath2)

        ofname2 = "%s/%s-%s.txt" % (odir, pdbid1, pdbid2)
        fp = open(ofname2, "w")
        line = "%s %s\n%s %s\n" % (pdbfpath1, chainid1, pdbfpath2, chainid2)
        fp.write(line)
        fp.close()
        print("Dumped txt file " + ofname2)

        # olf format for: from Bio import pairwise2
        #for index, (align1, align2, score, begin, end) in enumerate([ali]):
        for index, (align1, align2) in enumerate([ali]):
            ofname = "%s/%s-%s.fasta" % (odir, pdbid1, pdbid2)
            with open(ofname, "w") as handle:
                line = ">%s_%s\n%s\n>%s_%s\n%s\n" % (pdbfpath1, chainid1, align1, pdbfpath2, chainid2, align2)
                handle.write(line)
                print("Dumped fasta file ", ofname)





    @staticmethod
    def steric_clashes(fpath_pdb, list_of_chains, distance_cutoff=2, dump=True):

        structure,res = SBL_PDB_toolbox_base.get_structure_and_resolution(fpath_pdb)
        atoms = []
        for model in structure:
            for chain in model:
                chainid = chain.get_id()
                if not( chainid in list_of_chains):
                    continue
                atoms.extend( SBL_PDB_toolbox.get_protein_atoms_in_chain(chain) )

        coords = np.array([atom.coord for atom in atoms])
        atom_ids = [atom.get_full_id() for atom in atoms]

        # Compute pairwise distances
        dist_matrix = squareform(pdist(coords))
        # Find clashes
        clashes = []
        for i in range(len(atoms)):
            for j in range(i + 1, len(atoms)):
                dist = dist_matrix[i, j]
                if dist < distance_cutoff:
                    clashes.append((atom_ids[i], atom_ids[j], dist))

        # Print results
        print(f"\nFound {len(clashes)} steric clashes (cutoff: {distance_cutoff} Å):\n")
        for a1, a2, d in clashes:
            print(f"{a1[-1]} ({a1[2]}:{a1[3][1]}) -- {a2[-1]} ({a2[2]}:{a2[3][1]}): {d:.2f} Å")





    #https://www.wwpdb.org/documentation/file-format-content/format33/sect5.html
    # HELIX    1   1 LYS P   24  GLU P   38  1                                  15
    # 22 - 25        Integer        initSeqNum    Sequence number of the initial residue.
    # 32             Character      endChainID    Chain identifier for the chain containing
    # 34 - 37        Integer        endSeqNum     Sequence number of the terminal residue.
    # 39 - 40        Integer        helixClass    Helix class (see below).


    @staticmethod
    def list_helices(fname):
        Helix_class = ["Right-handed alpha", "Right-handed omega", "Right-handed pi", "Right-handed gamma", "Right-handed 3 - 10", "Left-handed alpha", "Left-handed omega", "Left-handed gamma", "2-7 ribbon/helix", "Polyproline"]

        n = 0
        lines = open(fname).readlines()
        for line in lines:
            if not re.search("^HELIX", line):
                continue
            # print(line)
            chain = line[31]
            b = int(line[21:25])
            e = int(line[33:37])
            c = int(line[38:40])
            hclass = Helix_class[ c ]
            n += e-b+1
            msg = "Helix of class %s in chain %s: %d-%d" % (hclass, chain, b, e)
            print(msg)
        print("Tot num residues involved in all helices:", n)



    # Given a clustering of resids: dump a spec file,
    # see https://sbl.inria.fr/doc/MolecularSystemLabelsTraits-user-manual.html
    # -- Example clustering file
    # #resid cluster_index
    # 1 1
    # 2 1
    # ...
    # 9 0
    # 10 0
    # ...
    # Example spec file
    # domains-template-begin Tone
    # D1 list-of resids
    # D2 list-of-resids
    # end
    # chains-enumeration-begin
    # A like Tone
    # end
    @staticmethod
    def dump_clustering_into_rmsdcomb_spec_file(odir, fpath_pdb, chain, clustering_fpath):
        clusters = []
        pairs = []
        with open(clustering_fpath) as cf:
            for line in cf:
                if line[0] == "#":
                    continue
                p = line.split() # pair (resid, cluster_index or cid)
                pairs.append( (int(p[0]), int(p[1])) )
        cid_values =  [p[1]  for p in pairs]
        cid_set    = set(cid_values)

        # groups all resids of the same cluster
        cluster_to_resids = {}
        for cid in list(cid_set): # process cluster whose index is cid
            resids = [p[0] for p in pairs if p[1]==cid]
            cluster_to_resids[cid] = sorted(resids) # int type to sort by ascending value

        # dump selection
        re_cid = re.compile(r"-k(\d+).txt")
        rem = re_cid.search(os.path.basename(clustering_fpath))
        if not rem:
            print(os.path.basename(clustering_fpath))
            sys.exit("Cluster filename dot not end with -k(\\d+).txt")
        clust_k = int(rem.group(1)) #
        ofp = "%s/domains-%s-%s-k%s.spec" % (odir, fpath_pdb, chain, clust_k)

        fp = open(ofp, "w")
        spec_text = "domains-template-begin template-name\n"
        for i in list(cluster_to_resids.keys()):
            resids_str = [str(r) for r in cluster_to_resids[i]]
            spec_text += "\nDom-%s %s" % (i,  format(" ".join(sorted(list( resids_str )))) )
        spec_text += "\nend\n"
        spec_text += "\nchains-enumeration-begin\n"
        spec_text += "%s like template-name\n"  % chain
        spec_text += "end\n"
        fp.write(spec_text)
        fp.close()
        print( ("Dumped " + ofp) )
        cmd = " -f %s.pdb --domain-labels %s --load-chains %s" % (fpath_pdb, ofp, chain)
        return cmd

    @staticmethod
    def process_chain(fpath_pdb, primary_sequence_mode, model_index, seq_of_chain, chain, res):
        chainid = chain.get_id()
        chain_info = PDB_chain_info_in_model(fpath_pdb, model_index, chainid, res)

        resids_full_desc = []

        num_aa_in_chain = 0
        res_with_incomplete_backbone = []
        for res in chain:
            assert(len(res)>0) # since res in chain ... not the result of SeqIO

            if not PDB.is_aa(res, standard=True): # keep a.a. only, discard HOH and other fancy residues
                chain_info.increment_non_aa_res()
                continue

            # ('my-name.pdb', 0, 'A', (' ', 2, ' '))
            # For the triple:(hetero_flag, residue_number, insertion_code)
            # eg (' ', 2, ' '), 'CA')
            fid = res.get_full_id()
            resname = res.get_resname()

            rid = fid[3][1] # resid
            ic = fid[3][2]  # insertion code
            record = (resname, rid, ic)
            #print(f"check here for record {record}")
            num_aa_in_chain += 1
            resids_full_desc.append( record )

            res_bb_ok = SBL_PDB_toolbox.is_residue_backbone_complete(res)
            if not res_bb_ok:
                res_with_incomplete_backbone.append( fid )


        # record iff the chain is from a protein
        if num_aa_in_chain>0:
            chain_info.set_seq_info(seq_of_chain)
            chain_info.set_struct_info(primary_sequence_mode, resids_full_desc, res_with_incomplete_backbone)
        return chain_info

    # returns a set <pdb_id, chain>
    # chains_selected: [] == ['*'];  or ['A', 'B', etc]
    @staticmethod
    def list_chains(fpath_pdb, chains_selected, seq_range=None, min_resolution=None, verbose=True):
        if not os.path.exists(fpath_pdb):
            exit( f"SBL_PDB_toolbox: file not found/does not exists {fpath_pdb}" )
        primary_seq_mode = None # SeqIO or SeqFromStruct
        structure,res = SBL_PDB_toolbox_base.get_structure_and_resolution(fpath_pdb)

        file_to_chains = dict()

        # create a selector if not empty and different from '*'
        if len(chains_selected)>1 or (len(chains_selected)==1 and chains_selected[0] != '*'):
            chain_filter = set(chains_selected)
        else:
            chain_filter = set()
        cs = {} # chain set

        # real size of the chain from sequences
        # https://biopython.org/docs/1.75/api/Bio.SeqIO.PdbIO.html
        # NB: parse() returns  a SetIO iterator
        # NB: record : Bio.SeqRecord.SeqRecord; record.seq : Bio.Seq.Seq
        chainid_to_numaa = dict()
        chainid_to_seq = dict()
        are_chains_set = False # some PDB files do not contain the SEQRES info
        for record in SeqIO.parse(fpath_pdb, "pdb-seqres"):
            #print("seq:", record.seq)
            chainid = record.annotations["chain"]
            chainid_to_numaa[chainid] = len(record.seq)
            chainid_to_seq[chainid] = record.seq
            are_chains_set = True
            primary_seq_mode = "SeqIO"


        # counting residues present in the chain
        # https://stackoverflow.com/questions/38027353/how-can-i-get-the-length-of-a-protein-chain-from-a-pdb-file-with-biopython
        model_index = -1
        ppb=PPBuilder()

        for model in structure:
            model_index += 1
            rid_min = 0
            rid_max = 0


            for chain in model:
                # PDB file does not contain SEQRES info: build it
                if are_chains_set is False:
                    primary_seq_mode =  "SeqFromStruct"
                    chainid = chain.get_id()
                    seq = SBL_PDB_toolbox.build_chain_seq_primary(chain)
                    chainid_to_seq [chainid] = seq
                    chainid_to_numaa[chainid] = len(seq)

                # Check: disregards chains containing only HETATM or DNA bases
                pp = ppb.build_peptides(chain, aa_only=True) # WARNING ! WILL NOT PROCESS DNA!
                if not pp:
                    print(f"Skipping chain {chain.get_id()} as it does not contain any valid AA residue.")
                    continue

                if len(chain_filter)>0 and not chain.get_id() in chain_filter:
                    continue
                chainid = chain.get_id()
                chain_in_model = SBL_PDB_toolbox.process_chain(fpath_pdb, primary_seq_mode, model_index, chainid_to_seq[chainid], chain, res)

                # check aims at getting rid of HET lines, cf "GLN A 227" in 1wdn.pdb e.g.
                if chainid in chainid_to_numaa:
                    cs[chainid] = chain_in_model # cs.append(chain_in_model)

            # chains
            if verbose:
                print( f"\nPDB_utils processing file {fpath_pdb} at resolution {res} angs.; num chains {len(chainid_to_seq)}" )
                for (k,v) in iter(cs.items()):
                    # Check : disregards empty objects -> something went wrong in the lines above!
                    if v is None:
                        print(f"Warning: object {k} is None, skipping")
                        continue

                    seq_range=None
                    with_aa=False
                    v.dump(seq_range, with_aa, min_resolution)
            return cs
