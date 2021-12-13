#! /usr/bin/env python3
# -*- coding: utf-8 -*-

import re  #regular expressions
import string
import sys #misc system
import os
import shutil
from tempfile import NamedTemporaryFile
from optparse import OptionParser
import SBL
"""
Copyright (c) 2008-2014 Inria Sophia Antipolis - Méditerranée (France).
All rights reserved.

This file is part of the STRUCTURAL BIOINFORMATICS LIBRARY (SBL, see http://sbl.inria.fr).
Inria freely grants, for the duration of the copyright, the worldwide non-exclusive right
to use this file for non-commercial research purposes only.
This file remains at your institution and is not published, distributed,
or otherwise transferred or made available to other than institution employees
and students involved in research under your supervision.

NO COMMERCIAL USE, EXPLOITATION NOR DISTRIBUTION IS AUTHORIZED BY THIS LICENSE.
PLEASE CONTACT Inria IF SUCH USE IS DESIRED (sbl-contact@inria.fr).

This file is provided "as is" and user undertakes to use the file on its own and entire liability.
Any express or implied warranties, including, but not limited to, the implied warranties of merchantability
and fitness for a particular purpose are disclaimed.

You should have received a copy of the license along with SBL (see LICENSE.txt).
If not, see <http://sbl.inria.fr/license>

Author(s)     : Tom Dreyfus <tom.dreyfus@inria.fr>
                Frederic Cazals <Frederic.Cazals@inria.fr>


This script reformats a PDB file to ensure

-- compliance with loaders from ESBTL.  the (chemical) element must be present.
for proteins atoms, it is added automatically if absent. nb: processing not applied to hetatoms.

-- compliance with the covalent structure builder.  the  atom naming in AMBER is used,
to that the following two fixes are implemented:
* indices of Hydrogens: moved after H if present before. for example: 2HG1 renamed as HG12
* Hydrogen indices: indices 2 and 3 systematically used, rather than indices 1 and 2.
for example: HB1 and HB2 become HB2 and HB3
"""


class Protein_PDB_cleaner:

    def __init__(self):

        self.renumareted_hydrogen = False

    """
    Getters
    """

    def get_record_name(self, line):
        return line[0:6].replace(" ", "")

    def get_atom_serial_number(self, line):
        return line[6:11].replace(" ", "")

    def get_atom_name(self, line):
        return line[12:16].replace(" ", "")

    def get_alternate_location(self, line):
        return line[16:17].replace(" ", "")

    def get_residue_name(self, line):
        return line[17:20].replace(" ", "")

    def get_chain_identifier(self, line):
        return line[21:22].replace(" ", "")

    def get_residue_sequence_number(self, line):
        return line[22:26].replace(" ", "")

    def get_insertion_code(self, line):
        return line[26:27].replace(" ", "")

    def get_x(self, line):
        return line[30:38].replace(" ", "")

    def get_y(self, line):
        return line[38:46].replace(" ", "")

    def get_z(self, line):
        return line[46:54].replace(" ", "")

    def get_occupancy_factor(self, line):
        return line[54:60].replace(" ", "")

    def get_temperature_factor(self, line):
        return line[60:66].replace(" ", "")

    # to remove blanks and see whether something remains
    def get_element(self, line):
        return line[76:78].replace(" ", "")

    def get_charge(self, line):
        return line[78:80].replace(" ", "")

    """
    Setters
    """

    def set_field(self, line, value, pos):
        line = list(line)
        for i in range(len(value)):
            line[pos+i] = value[i]
        line = "".join(line)
        return line

    def set_record_name(self, line, record_name):
        return self.set_field(line, record_name, 0)

    def set_atom_serial_number(self, line, serial):
        return self.set_field(line, serial, 6)

    def set_atom_name(self, line, name):
        return self.set_field(line, name, 12)

    def set_alternate_location(self, line, alt):
        return self.set_field(line, alt, 16)

    def set_residue_name(self, line, resname):
        return self.set_field(line, resname, 17)

    def set_chain_identifier(self, line, chain_id):
        return self.set_field(line, chain_id, 21)

    def set_residue_sequence_number(self, line, resid):
        return self.set_field(line, resid, 22)

    def set_insertion_code(self, line, inscode):
        return self.set_field(line, inscode, 26)

    def set_x(self, line, x):
        return self.set_field(line, x, 30)

    def set_y(self, line, y):
        return self.set_field(line, y, 38)

    def set_z(self, line, z):
        return self.set_field(line, z, 46)

    def set_occupancy_factor(self, line, occ):
        return self.set_field(line, occ, 54)

    def set_temperature_factor(self, line, temp):
        return self.set_field(line, temp, 60)

    def set_element(self, line, elem):
        return self.set_field(line, elem, 76)

    def set_charge(self, line, charge):
        return self.set_field(line, charge, 78)

    """
    Corrections
    """

    def get_element_from_atom_name(self, line):

        if self.get_record_name(line) != "ATOM":
            exit("Try to access atom name from a line with record name %s" % self.get_record_name(line))
        else:
            return self.get_atom_name(line)[0]

    def check_atom_name_aliases(self, line):

        atom_name = self.get_atom_name(line)
        if atom_name == "1H":
            line = self.set_atom_name(line, "H1")
        if atom_name == "2H":
            line = self.set_atom_name(line, "H2")
        if atom_name == "3H":
            line = self.set_atom_name(line, "H3")
        if atom_name == "1HA":
            line = self.set_atom_name(line, "HA1")
        if atom_name == "2HA":
            line = self.set_atom_name(line, "HA2")
        if atom_name == "1HB":
            line = self.set_atom_name(line, "HB1")
        if atom_name == "2HB":
            line = self.set_atom_name(line, "HB2")
        if atom_name == "3HB":
            line = self.set_atom_name(line, "HB3")
        if atom_name == "1HD":
            line = self.set_atom_name(line, "HD1")
        if atom_name == "2HD":
            line = self.set_atom_name(line, "HD2")
        if atom_name == "1HD1":
            line = self.set_atom_name(line, "HD11")
        if atom_name == "2HD1":
            line = self.set_atom_name(line, "HD12")
        if atom_name == "3HD1":
            line = self.set_atom_name(line, "HD13")
        if atom_name == "1HG":
            line = self.set_atom_name(line, "HG1")
        if atom_name == "2HG":
            line = self.set_atom_name(line, "HG2")
        if atom_name == "1HG1":
            line = self.set_atom_name(line, "HG11")
        if atom_name == "2HG1":
            line = self.set_atom_name(line, "HG12")
        if atom_name == "3HG1":
            line = self.set_atom_name(line, "HG13")
        if atom_name == "1HG2":
            line = self.set_atom_name(line, "HG21")
        if atom_name == "2HG2":
            line = self.set_atom_name(line, "HG22")
        if atom_name == "3HG2":
            line = self.set_atom_name(line, "HG23")

        return line

    #By convention, some residues have heavy atoms with two bonding
    #hydrogens enumerated 2 and 3. When they are enumareted 1 and 2,
    #we switch to the convention
    def renumerate_hydrogens(self, line):

        if self.get_residue_name(line) == "TYR" and self.get_atom_name(line) == "HB1":
            self.renumareted_hydrogen = True
            return self.set_atom_name(line, "HB2")

        if self.renumareted_hydrogen and self.get_residue_name(line) == "TYR" and self.get_atom_name(line) == "HB2":
            self.renumareted_hydrogen = False
            return self.set_atom_name(line, "HB3")

        if self.get_residue_name(line) == "ILE" and self.get_atom_name(line) == "HG11":
            self.renumareted_hydrogen = True
            return self.set_atom_name(line, "HG12")

        if self.renumareted_hydrogen and self.get_residue_name(line) == "ILE" and self.get_atom_name(line) == "HG12":
            self.renumareted_hydrogen = False
            return self.set_atom_name(line, "HG13")

        if self.get_residue_name(line) == "CYS" and self.get_atom_name(line) == "HB1":
            self.renumareted_hydrogen = True
            return self.set_atom_name(line, "HB2")

        if self.renumareted_hydrogen and self.get_residue_name(line) == "CYS" and self.get_atom_name(line) == "HB2":
            self.renumareted_hydrogen = False
            return self.set_atom_name(line, "HB3")

        if self.get_residue_name(line) == "GLY" and self.get_atom_name(line) == "HA1":
            self.renumareted_hydrogen = True
            return self.set_atom_name(line, "HA2")

        if self.renumareted_hydrogen and self.get_residue_name(line) == "GLY" and self.get_atom_name(line) == "HA2":
            self.renumareted_hydrogen = False
            return self.set_atom_name(line, "HA3")

        if self.get_residue_name(line) == "GLU" and self.get_atom_name(line) == "HB1":
            self.renumareted_hydrogen = True
            return self.set_atom_name(line, "HB2")

        if self.renumareted_hydrogen and self.get_residue_name(line) == "GLU" and self.get_atom_name(line) == "HB2":
            self.renumareted_hydrogen = False
            return self.set_atom_name(line, "HB3")

        if self.get_residue_name(line) == "GLU" and self.get_atom_name(line) == "HG1":
            self.renumareted_hydrogen = True
            return self.set_atom_name(line, "HG2")

        if self.renumareted_hydrogen and self.get_residue_name(line) == "GLU" and self.get_atom_name(line) == "HG2":
            self.renumareted_hydrogen = False
            return self.set_atom_name(line, "HG3")

        if self.get_residue_name(line) == "PRO" and self.get_atom_name(line) == "HB1":
            self.renumareted_hydrogen = True
            return self.set_atom_name(line, "HB2")

        if self.renumareted_hydrogen and self.get_residue_name(line) == "PRO" and self.get_atom_name(line) == "HB2":
            self.renumareted_hydrogen = False
            return self.set_atom_name(line, "HB3")

        if self.get_residue_name(line) == "PRO" and self.get_atom_name(line) == "HD1":
            self.renumareted_hydrogen = True
            return self.set_atom_name(line, "HD2")

        if self.renumareted_hydrogen and self.get_residue_name(line) == "PRO" and self.get_atom_name(line) == "HD2":
            self.renumareted_hydrogen = False
            return self.set_atom_name(line, "HD3")

        if self.get_residue_name(line) == "PRO" and self.get_atom_name(line) == "HG1":
            self.renumareted_hydrogen = True
            return self.set_atom_name(line, "HG2")

        if self.renumareted_hydrogen and self.get_residue_name(line) == "PRO" and self.get_atom_name(line) == "HG2":
            self.renumareted_hydrogen = False
            return self.set_atom_name(line, "HG3")

        if self.get_residue_name(line) == "ASP" and self.get_atom_name(line) == "HB1":
            self.renumareted_hydrogen = True
            return self.set_atom_name(line, "HB2")

        if self.renumareted_hydrogen and self.get_residue_name(line) == "ASP" and self.get_atom_name(line) == "HB2":
            self.renumareted_hydrogen = False
            return self.set_atom_name(line, "HB3")

        if self.get_residue_name(line) == "GLN" and self.get_atom_name(line) == "HB1":
            self.renumareted_hydrogen = True
            return self.set_atom_name(line, "HB2")

        if self.renumareted_hydrogen and self.get_residue_name(line) == "GLN" and self.get_atom_name(line) == "HB2":
            self.renumareted_hydrogen = False
            return self.set_atom_name(line, "HB3")



        return line

    def repair_atom_line(self, line):

        line = self.check_atom_name_aliases(line)
        line = self.renumerate_hydrogens(line)

        element = self.get_element(line)
        if len(element) == 0:
            element = self.get_element_from_atom_name(line)
            line = self.set_element(line, element)
        return line

    """
    Main routine
    """

    def run(self, pdb_in, pdb_out):

        fp_in = open(pdb_in, "r")
        fp_out = open(pdb_out, "w")

        for line in fp_in:

            if self.get_record_name(line) == "ATOM":
                line = self.repair_atom_line(line)

            fp_out.write(line)

        fp_in.close()
        fp_out.close()



parser = OptionParser()

parser.add_option("-p", "--pdb", dest="pdb", type="string", help="Input PDB file")
parser.add_option("-o", "--output", dest="output", type="string", help="Output PDB file (if none specified, replace the input PDB file)" )
(options, args) = parser.parse_args()

if not options.pdb:
    sys.exit("You must provide a valid PDB file.")
else:
    if options.output:
        Protein_PDB_cleaner().run(options.pdb, options.output)
    else:
        Protein_PDB_cleaner().run(options.pdb, "tmp.pdb")
        shutil.move("tmp.pdb", options.pdb)
