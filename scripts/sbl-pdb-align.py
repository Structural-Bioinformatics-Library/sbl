#! /usr/bin/python -W ignore
# adapted from https://gist.github.com/andersx/6354971#file-align-py
# see also test_PDB_StructureAlignment.py

import sys
import argparse
import os.path
import pdb
import re

import Bio.PDB
from Bio import SeqIO
from Bio import pairwise2
from Bio import AlignIO

from SBL import SBL_PDB_toolbox
from SBL_PDB_toolbox  import SBL_PDB_toolbox

class Aligner:
    # NB: om obtained from vars(options): keys not set have value None
    def __init__(self, options):
        self.options = options

        if len(self.options.fnames)!=2:
            sys.exit("I need two pdb files")
        if len(self.options.chains)!=2:
            sys.exit("I need two chains")

        self.odir = os.path.split(self.options.fnames[0])[0]
        if self.odir == "":
            self.odir = "."
        self.pdbid_4L_1 = os.path.splitext(os.path.split(self.options.fnames[0])[1])[0]
        self.pdbid_4L_2 = os.path.splitext(os.path.split(self.options.fnames[1])[1])[0]

        # structures and chain selection
        # todo: provide model numbers?
        pdb_parser = Bio.PDB.PDBParser(QUIET = True)
        self.structure_1 = pdb_parser.get_structure("structure_1", self.options.fnames[0])
        self.model_1 = self.structure_1[0]
        self.structure_2 = pdb_parser.get_structure("structure_2", self.options.fnames[1])
        self.model_2 = self.structure_2[0]

        self.chain_1 = self.select_chain_in_model(self.model_1, self.options.chains[0])
        assert(self.chain_1 != None)
        print("pdb_id1 and chain 1:", os.path.split(self.options.fnames[0])[1], self.chain_1.get_id())

        self.chain_2 = self.select_chain_in_model(self.model_2, self.options.chains[1])
        assert(self.chain_2 != None)
        print("pdb_id2 and chain 2:", os.path.split(self.options.fnames[1])[1], self.chain_2.get_id())

        # sequences and seq records
        # NB: parse() returns a SeqRecord iterator
        record_iter_1 = SeqIO.parse(self.options.fnames[0], "pdb-seqres")
        record_iter_2 = SeqIO.parse(self.options.fnames[1], "pdb-seqres")
        chain_record_1 = self.select_chain_record(record_iter_1, self.chain_1.get_id())
        chain_record_2 = self.select_chain_record(record_iter_2, self.chain_2.get_id())
        self.seq_1 = chain_record_1.seq
        self.seq_2 = chain_record_2.seq
        print("Sequences have length:", len(self.seq_1), len(self.seq_2), "\n")
        alignments = Bio.pairwise2.align.globalxx(self.seq_1, self.seq_2)
        scores = [ali.score for ali in alignments]
        print("+++Seq align with Bio.pairwise2 num alignments with scores:", len(alignments), scores)
        # Alignment(seqA='MES...QAA', seqB='MES...QAA', score=425.0, start=0, end=429) #end:past the end
        best_ali = alignments[ scores.index(max(scores)) ]
        SBL_PDB_toolbox.save_pairwise2_alignment(best_ali, self.pdbid_4L_1, self.pdbid_4L_2, self.odir)


        # resid range selection
        self.atoms_to_be_aligned = set(range(1, max(len(self.seq_1), len(self.seq_2))))


    def select_chain_in_model(self, model, chain_id):
        for chain in model:
            if chain.get_id() == chain_id:
                return chain
        return None

    # Exple: SeqRecord(seq=Seq('ADKKLVVATDTAFVPFEFKQGDLYVGFDVDLWAAIAKELKLDYELKPMDFSGII...EPK'), id='1GGG:A', name='1GGG:A', description='UNP:P10344 GLNH_ECOLI', dbxrefs=['UNP:P10344', 'UNP:GLNH_ECOLI'])
    def select_chain_record(self, seq_records, chain_id):
        for record in seq_records:
            cid = re.split(":", record.name)[1]
            if cid == chain_id:
                return record
        return None

    def get_CA_in_set(self, chain, aset):
        atoms = []
        for res in chain:
            if res.get_id()[1] in aset:
                atoms.append(res['CA'])
        return atoms

    def get_resids_in_range(self, chain):
        resids = set()
        for res in chain:
            if res.get_id()[1] in self.atoms_to_be_aligned:
                resids.add(res.get_id()[1])
        return resids

    # perfrom the struct align using the common resids in set_12
    # also rewrite the second structure
    def align_struct(self, chain_1, chain_2):

        set_1 = self.get_resids_in_range(self.chain_1)
        set_2 = self.get_resids_in_range(self.chain_2)
        set_12 = set_1.intersection(set_2)
        msg = "\n+++Struct align, num residues chain_1:%d chain_2:%d intersection:%d" % (len(set_1), len(set_2), len(set_12))
        print(msg)

        # List of atoms to be aligned: CA here
        atoms_1 = self.get_CA_in_set(chain_1, set_12)
        atoms_2 = self.get_CA_in_set(chain_2, set_12)

        # Now we initiate the superimposer: NB: rigid motion applied to whole model -- not just chain
        assert(len(atoms_1) == len(atoms_2))
        super_imposer = Bio.PDB.Superimposer()
        super_imposer.set_atoms(atoms_1, atoms_2)
        super_imposer.apply(self.model_2.get_atoms())

        # Print RMSD:
        msg = "lRMSD for the id alignment using %d residues: %.2f" % (len(set_12), super_imposer.rms)
        print(msg)

        # Save the aligned version of 1UBQ.pdb
        fname, fname_ext = os.path.splitext(self.options.fnames[1])
        ofname = fname + "-aligned" + fname_ext

        io = Bio.PDB.PDBIO()
        io.set_structure(self.structure_2)
        io.save(ofname)

        print("Files: ", self.options.fnames[0], ofname)
        SBL_PDB_toolbox.save_vmd_state(self.options.fnames[0], self.chain_1.get_id(), \
                                       ofname, self.chain_2.get_id(), self.odir)


    def run(self):
        self.align_struct(self.chain_1, self.chain_2)


# Main
#i################################################################################

parser = argparse.ArgumentParser(description='My parser')
parser.add_argument("-f", "--fnames", nargs='+', dest="fnames", help="Two structures/PDB files")
parser.add_argument("--chains", nargs='+', dest="chains", default=["A", "A"], help="fname")
parser.add_argument("-a", "--ali", nargs='+', dest="ali", help="Alignment type: s:seq S:struct")

options = parser.parse_args()
# https://docs.python.org/3/library/argparse.html
#options = vars(options) # conversion to dictionary ... if {} needed
ali   = Aligner(options)
ali.run()
