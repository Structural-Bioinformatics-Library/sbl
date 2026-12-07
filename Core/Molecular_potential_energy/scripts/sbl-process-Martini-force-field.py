#!/usr/bin/env python3

import re  #regular expressions 
import sys #misc system
import os
from optparse import OptionParser
import pdb
import SBL

class MartiniForceFieldParser:

    def __init__(self):

        #Current section
        self.section = None

        #Map an atom type to its properties (index, mass, charge)
        self.atom_type_dict = {}
        
        #Map the lj attractive and repulsive parameters (index1, index2, attractive, repulsive)
        self.lj_dict = []
        
        self.fudge_QQ = 0.
        self.fudge_LJ = 0.

        #Dict of residues form their name to their atoms, bonds, constraints, angles and dihedrals
        self.residues = {}

    #############################################################

    def print_atom_type(self, fp, name, index, mass):
        
        fp.write(" <Type name=\"%d\" class=\"%s\" element=\"%s\" mass=\"%s\"/>\n" % (index, name, name, mass))

    def print_atom_types(self, fp):
        
        fp.write(" <AtomTypes>\n")
        for name in self.atom_type_dict:
            params = self.atom_type_dict[name]
            self.print_atom_type(fp, name, params[0], params[1])
        fp.write(" </AtomTypes>\n")
        
    def print_residue_atom(self, fp, res, atom):

        #Uniquely identify an atom in a residue by adding to him the
        #residue name and its index
        fp.write("   <Atom name=\"%s-%s-%s\" type=\"%d\"/>\n" % (atom[1], res, atom[0], self.atom_type_dict[atom[1]][0]))
        
    def print_residue_bond(self, fp, index_1, index_2):
        
        fp.write("   <Bond from=\"%d\" to=\"%d\"/>\n" % (index_1, index_2))
        
    def print_residue(self, fp, res, atoms, bonds, constraints):
        
        fp.write("  <Residue name=\"%s\">\n" % res)
        for atom in atoms:
            self.print_residue_atom(fp, res, atom)   
        for bond in bonds:
            self.print_residue_bond(fp, int(bond[0])-1, int(bond[1])-1)
        for bond in constraints:
            self.print_residue_bond(fp, int(bond[0])-1, int(bond[1])-1)

        fp.write("   <ExternalBond from =\"0\"/>\n")           
        fp.write("   <ExternalBond from =\"0\"/>\n")      
        fp.write("  </Residue>\n")
        
    def print_residues(self, fp):
        
        fp.write(" <Residues>\n")
        for res in self.residues:
            self.print_residue(fp, res, self.residues[res]["atoms"], self.residues[res]["bonds"], self.residues[res]["constraints"])
            
        fp.write(" </Residues>\n")
        
    def print_harmonic_bond_force(self, fp):
        
        fp.write(" <HarmonicBondForce>\n")
        for res in self.residues:
            for bond in self.residues[res]["bonds"]:
                index_1 = int(bond[0])-1
                atom_1 = self.residues[res]["atoms"][index_1][1]
                index_2 = int(bond[1])-1
                atom_2 = self.residues[res]["atoms"][index_2][1]
                fp.write("   <Bond class1=\"%s-%s-%s\" class2=\"%s-%s-%s\" length=\"%s\" k=\"%s\"/>\n" % (atom_1, res, index_1, atom_2, res, index_2, bond[2], bond[3]))
            for bond in self.residues[res]["constraints"]:
                index_1 = int(bond[0])-1
                atom_1 = self.residues[res]["atoms"][index_1][1]
                index_2 = int(bond[1])-1
                atom_2 = self.residues[res]["atoms"][index_2][1]
                fp.write("   <Bond class1=\"%s-%s-%s\" class2=\"%s-%s-%s\" length=\"%s\" k=\"1.\"/>\n" % (atom_1, res, index_1, atom_2, res, index_2, bond[2]))
        fp.write(" </HarmonicBondForce>\n")
        
    def print_harmonic_angle_force(self, fp):
        
        fp.write(" <HarmonicAngleForce>\n")
        for res in self.residues:
            for angle in self.residues[res]["angles"]:
                index_1 = int(angle[0])-1
                atom_1 = self.residues[res]["atoms"][index_1][1]
                index_2 = int(angle[1])-1
                atom_2 = self.residues[res]["atoms"][index_2][1]
                index_3 = int(angle[2])-1
                atom_3 = self.residues[res]["atoms"][index_3][1]
                fp.write("   <Angle class1=\"%s-%s-%s\" class2=\"%s-%s-%s\"  class3=\"%s-%s-%s\" angle=\"%s\" k=\"%s\"/>\n" % (atom_1, res, index_1, atom_2, res, index_2, atom_3, res, index_3, angle[3], angle[4]))
        fp.write(" </HarmonicAngleForce>\n")
        
    def print_periodic_torsion_force(self, fp):
        
        fp.write(" <PeriodicTorsionForce>\n")
        for res in self.residues:
            for dihedral in self.residues[res]["dihedrals"]:
                index_1 = int(dihedral[0])-1
                atom_1 = self.residues[res]["atoms"][index_1][1]
                index_2 = int(dihedral[1])-1
                atom_2 = self.residues[res]["atoms"][index_2][1]
                index_3 = int(dihedral[2])-1
                atom_3 = self.residues[res]["atoms"][index_3][1]
                index_4 = int(dihedral[3])-1
                atom_4 = self.residues[res]["atoms"][index_4][1]
                fp.write("   <Improper class1=\"%s-%s-%s\" class2=\"%s-%s-%s\"  class3=\"%s-%s-%s\" class4=\"%s-%s-%s\" periodicity1=\"2\" phase1=\"%s\" k1=\"%s\"/>\n" % (atom_1, res, index_1, atom_2, res, index_2, atom_3, res, index_3, atom_4, res, index_4, dihedral[4], dihedral[5]))
        fp.write(" </PeriodicTorsionForce>\n")
        
    def print_atom_non_bonded_force(self, fp, index, charge):
        
        fp.write("  <Atom type=\"%d\" charge=\"%s\" sigma=\"0.\" epsilon=\"0.\"/>\n" % (index, charge))
        
    def print_pair_non_bonded_force(self, fp, index_1, index_2, attractive, repulsive):
        
        fp.write("  <Pair type1=\"%d\" type2=\"%d\" attractive=\"%s\" repulsive=\"%s\"/>\n" % (index_1, index_2, attractive, repulsive))
        
    def print_non_bonded_force(self, fp):
        
        fp.write(" <NonbondedForce coulomb14scale=\"%s\" lj14scale=\"%s\">\n" % (self.fudge_QQ, self.fudge_LJ))
        for name in self.atom_type_dict:
            params = self.atom_type_dict[name]
            self.print_atom_non_bonded_force(fp, params[0], params[2])
        for index in range(len(self.lj_dict)):
            params = self.lj_dict[index]
            self.print_pair_non_bonded_force(fp, params[0], params[1], params[2], params[3])
        fp.write(" </NonbondedForce>\n")
        
    def print_ffxml(self, fname):

        fp = open(fname, 'w')
        fp.write("<ForceField>\n")

        self.print_atom_types(fp)
        self.print_residues(fp)
        self.print_harmonic_bond_force(fp)
        self.print_harmonic_angle_force(fp)
        self.print_periodic_torsion_force(fp)
        self.print_non_bonded_force(fp)

        
        fp.write("</ForceField>\n")
        fp.close()

    #############################################################

    def parse_defaults(self, line):

        rem_params = re.search(r'^\s*([^\s]+)\s+([^\s]+)', line)
        if rem_params:
            self.fudge_QQ = rem_params.group(1)
            self.fudge_LJ = rem_params.group(2)
                    
    def parse_atom_types(self, line):
        
        rem_params = re.search(r'^\s*([^\s]+)\s+([^\s]+)\s+([^\s]+)\s+([^\s]+)\s+([^\s]+)\s+([^\s]+)', line)
        if rem_params:
            atom_type = rem_params.group(1)
            index = len(self.atom_type_dict)
                    
            mass = rem_params.group(2)
            charge = rem_params.group(3)
            pname = rem_params.group(4)
            c6 = rem_params.group(5)
            c12 = rem_params.group(5)

            self.atom_type_dict[atom_type] = [index, mass, charge]

    def parse_nonbond_params(self, line):
        
        rem_params = re.search(r'^\s*([^\s]+)\s+([^\s]+)\s+([^\s]+)\s+([^\s]+)\s+([^\s]+)', line)
        if rem_params:
            type1 = rem_params.group(1)
            type2 = rem_params.group(2)
            funct = rem_params.group(3)
            att = rem_params.group(4)
            rep = rem_params.group(5)

            self.lj_dict.append([self.atom_type_dict[type1][0], self.atom_type_dict[type2][0], att, rep])

    def parse_molecule_type(self, line):
        
        rem_params = re.search(r'^\s*([^\s]+)\s+([^\s]+)', line)
        if rem_params:
            name = rem_params.group(1)
            nrexcl = rem_params.group(2)

            self.residues[name] = {"atoms":[],"bonds":[],"constraints":[],"angles":[],"dihedrals":[]}
            return name

    def parse_atom_molecule(self, line, res):
        
        rem_params = re.search(r'^\s*([^\s]+)\s+([^\s]+)\s+([^\s]+)\s+([^\s]+)\s+([^\s]+)\s+([^\s]+)\s+([^\s]+)', line)
        if rem_params:
            index = int(rem_params.group(1))
            atom_type = rem_params.group(2)
            if atom_type in "AC1" or atom_type in "AC2":
                print("Found atom %s which is not included in the set of declared atoms : change it to a known atom" % atom_type)
                if atom_type in "AC1":
                    atom_type = "SC1"
                if atom_type in "AC2":
                    atom_type = "SC2"
            resnr = rem_params.group(3)
            residue = rem_params.group(4)
            atom = rem_params.group(5)
            cgnr = rem_params.group(6)
            charge = rem_params.group(7)

            if float(self.atom_type_dict[atom_type][2]) == 0:
                self.atom_type_dict[atom_type][2] = charge
                
            self.residues[res]["atoms"].append([index, atom_type, charge])
            
    def parse_bonds_molecule(self, line, residue):
        
        rem_params = re.search(r'^\s*([^\s]+)\s+([^\s]+)\s+([^\s]+)\s+([^\s]+)\s+([^\s]+)', line)
        if rem_params:
            index_1 = int(rem_params.group(1))
            index_2 = int(rem_params.group(2))
            funct = rem_params.group(3)
            length = rem_params.group(4)
            force = rem_params.group(5)
            self.residues[residue]["bonds"].append([index_1, index_2, length, force])

    def parse_constraints_molecule(self, line, residue):
        
        rem_params = re.search(r'^\s*([^\s]+)\s+([^\s]+)\s+([^\s]+)\s+([^\s]+)', line)
        if rem_params:
            index_1 = int(rem_params.group(1))
            index_2 = int(rem_params.group(2))
            funct = rem_params.group(3)
            length = rem_params.group(4)
            self.residues[residue]["constraints"].append([index_1, index_2, length])

    def parse_angles_molecule(self, line, residue):
        
        rem_params = re.search(r'^\s*([^\s]+)\s+([^\s]+)\s+([^\s]+)\s+([^\s]+)\s+([^\s]+)\s+([^\s]+)', line)
        if rem_params:
            index_1 = int(rem_params.group(1))
            index_2 = int(rem_params.group(2))
            index_3 = int(rem_params.group(3))
            funct = rem_params.group(4)
            length = rem_params.group(5)
            force = rem_params.group(6)
            self.residues[residue]["angles"].append([index_1, index_2, index_3, length, force])

    def parse_dihedrals_molecule(self, line, residue):
        
        rem_params = re.search(r'^\s*([^\s]+)\s+([^\s]+)\s+([^\s]+)\s+([^\s]+)\s+([^\s]+)\s+([^\s]+)\s+([^\s]+)', line)
        if rem_params:
            index_1 = int(rem_params.group(1))
            index_2 = int(rem_params.group(2))
            index_3 = int(rem_params.group(3))
            index_4 = int(rem_params.group(4))
            funct = rem_params.group(5)
            length = rem_params.group(6)
            force = rem_params.group(7)
            self.residues[residue]["dihedrals"].append([index_1, index_2, index_3, index_4, length, force])
        
    def parse_input_file(self, fname):

        fp = open(fname)
        residue = None
        
        for line in fp:
            
            rem_comment = re.search(r'^\s*;', line)
            if rem_comment:
                continue

            rem_section = re.search(r'^\s*\[\s*([^\s]+)\s*\]', line)
            if rem_section:

                self.section = rem_section.group(1)
                continue

            if self.section == None:
                continue

            if "defaults" in self.section :
                self.parse_defaults(line)
                continue

            if "atomtypes" in self.section :
                self.parse_atom_types(line)
                continue

            if "nonbond_params" in self.section :
                self.parse_nonbond_params(line)
                continue

            if "moleculetype" in self.section :
                res = self.parse_molecule_type(line)
                if res != None:
                    residue = res
                continue
            
            if "atoms" in self.section :
                self.parse_atom_molecule(line, residue)
                continue
                
            if "bonds" in self.section :
                self.parse_bonds_molecule(line, residue)
                continue

            if "constraints" in self.section :
                self.parse_constraints_molecule(line, residue)
                continue

            if "angles" in self.section :
                self.parse_angles_molecule(line, residue)
                continue

            if "dihedrals" in self.section :
                self.parse_dihedrals_molecule(line, residue)
                continue

    #############################################################
                
        
parser = MartiniForceFieldParser()
for inputfile in sys.argv[1:] :
    parser.parse_input_file(inputfile)
parser.print_ffxml("martini.xml")
                    
