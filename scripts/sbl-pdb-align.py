#! /usr/bin/python
# adapted from https://gist.github.com/andersx/6354971#file-align-py
# see also test_PDB_StructureAlignment.py

import sys
import argparse
import Bio.PDB
import os.path
import pdb

class Aligner:
    # NB: om obtained from vars(options): keys not set have value None
    def __init__(self, options):
        self.options = options

        if len(self.options.fnames)!=2:
            sys.exit("I need two pdb files")
        if len(self.options.chains)!=2:
            sys.exit("I need two chains")

        # todo: indices
        self.id_start = 1
        self.id_end   = 70
        self.atoms_to_be_aligned = set(range(self.id_start, self.id_end + 1))

        pdb_parser = Bio.PDB.PDBParser(QUIET = True)
        self.structure_1 = pdb_parser.get_structure("structure_1", self.options.fnames[0])
        self.structure_2 = pdb_parser.get_structure("structure_2", self.options.fnames[1])

    def select_chain(self, model, chainid):
        for chain in model:
            if chain.get_id() == chainid:
                return chain
        return None

    def get_resids_in_range(self, chain):
        resids = set()
        for res in chain:
            if res.get_id()[1] in self.atoms_to_be_aligned:
                resids.add(res.get_id()[1])
        return resids

    def get_CA_in_set(self, chain, aset):
        atoms = []
        for res in chain:
            if res.get_id()[1] in aset:
                atoms.append(res['CA'])
        return atoms

    def run(self):
        # todo: provide model numbers?
        model_1 = self.structure_1[0]
        model_2 = self.structure_2[0]

        # Residues in model_1
        chain_1 = self.select_chain(model_1, self.options.chains[0])
        assert(chain_1 != None)
        chain_1_id = chain_1.get_id(); print("Chain 1:", chain_1_id)

        chain_2 = self.select_chain(model_2, self.options.chains[1])
        assert(chain_2 != None)
        chain_2_id = chain_2.get_id(); print("Chain 2:", chain_2_id)

        set_1 = self.get_resids_in_range(chain_1)
        set_2 = self.get_resids_in_range(chain_2)
        set_12 = set_1.intersection(set_2)
        print("Num residues for chain_1 chain_2 intersection:", len(set_1), len(set_2), len(set_12))

        # List of atoms to be aligned: CA here
        atoms_1 = self.get_CA_in_set(chain_1, set_12)
        atoms_2 = self.get_CA_in_set(chain_2, set_12)

        # Now we initiate the superimposer: NB: rigid motion applied to whole model -- not just chain
        assert(len(atoms_1) == len(atoms_2))
        super_imposer = Bio.PDB.Superimposer()
        super_imposer.set_atoms(atoms_1, atoms_2)
        super_imposer.apply(model_2.get_atoms())

        # Print RMSD:
        print("lRMSD:", super_imposer.rms)

        # Save the aligned version of 1UBQ.pdb
        fname, fname_ext = os.path.splitext(self.options.fnames[1])
        ofname = fname + "-aligned" + fname_ext

        io = Bio.PDB.PDBIO()
        io.set_structure(self.structure_2)
        io.save(ofname)

        print("Files: ", self.options.fnames[0], ofname)

# Main
#i################################################################################

parser = argparse.ArgumentParser(description='My parser')
parser.add_argument("-f", "--fnames", nargs='+', dest="fnames", help="Two structures/PDB files")
parser.add_argument("--chains", nargs='+', dest="chains", default=["A", "A"], help="fname")

options = parser.parse_args()
# https://docs.python.org/3/library/argparse.html
#options = vars(options) # conversion to dictionary ... if {} needed
ali   = Aligner(options)
ali.run()
