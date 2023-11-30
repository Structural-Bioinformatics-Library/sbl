#! /usr/bin/python
# adapted from https://gist.github.com/andersx/6354971#file-align-py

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

        # todo: indices
        self.id_start = 1
        self.id_end   = 70
        self.atoms_to_be_aligned = range(self.id_start, self.id_end + 1)

        pdb_parser = Bio.PDB.PDBParser(QUIET = True)
        self.structure_1 = pdb_parser.get_structure("structure_1", self.options.fnames[0])
        self.structure_2 = pdb_parser.get_structure("structure_2", self.options.fnames[1])

    def run(self):
        # todo: provide model numbers?
        model_1 = self.structure_1[0]
        model_2 = self.structure_2[0]

        # List of atoms to be aligned: CA here
        atoms_1 = []
        atoms_2 = []

        # Atoms in model_1
        for chain_1 in model_1:
            print(chain_1.__repr__())
            for ref_res in chain_1:
                # Check if residue number ( .get_id() ) is in the list
                if ref_res.get_id()[1] in self.atoms_to_be_aligned:
                    # Append CA atom to list
                    atoms_1.append(ref_res['CA'])

        # Atoms in model_2
        for chain_2 in model_2:
            print(chain_2.__repr__())
            for sample_res in chain_2:
                if sample_res.get_id()[1] in self.atoms_to_be_aligned:
                    atoms_2.append(sample_res['CA'])

        # Now we initiate the superimposer
        print(len(atoms_1), len(atoms_2))
        super_imposer = Bio.PDB.Superimposer()
        super_imposer.set_atoms(atoms_1, atoms_2)
        super_imposer.apply(model_2.get_atoms())

        # Print RMSD:
        print(super_imposer.rms)

        # Save the aligned version of 1UBQ.pdb
        fname, fname_ext = os.path.splitext(self.options.fnames[1])
        ofname = filename + "-aligned" + fname_ext
        sys.exit(ofname)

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
