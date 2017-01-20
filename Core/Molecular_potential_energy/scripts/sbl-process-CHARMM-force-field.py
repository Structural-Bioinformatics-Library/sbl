#!/usr/bin/python

from parmed.charmm import CharmmParameterSet

import re  #regular expressions 
import sys #misc system
import os
from optparse import OptionParser
import pdb
import SBL

class CharmmForceFieldParser:

    def __init__(self):

        self.params = CharmmParameterSet()

    #############################################################
        
    def parse_input_file(self, fname):

        self.params.read_stream_file(fname)
        
    def parse_input_files(self, fnames):

        for fname in fnames:
            self.parse_input_file(fname)

    #############################################################

    def get_element(self, name):
        
        element = name
        if len(element) <= 1:
            element = name
        elif not element[1].islower:
            element = element[0]
        else:
            element = element[0:1]

        return element
            
    def print_atom_type(self, fp, name, atype, index, mass):
        
        fp.write(" <Type name=\"%d\" class=\"%s\" element=\"%s\" mass=\"%s\"/>\n" % (index, atype, name, mass))

    def print_atom_types(self, fp):
        
        fp.write(" <AtomTypes>\n")
        for name in self.params.atom_types.keys():
            atom = self.params.atom_types[name]
            element = self.get_element(name)
            self.print_atom_type(fp, element, name, atom._idx, atom.mass)
        fp.write(" </AtomTypes>\n")
        
    def print_residue_atom(self, fp, res, atom):

        #Uniquely identify an atom in a residue by adding to him the
        #residue name and its index
        element = self.get_element(atom.name)
        fp.write("   <Atom name=\"%s-%s-%s\" type=\"%s\"/>\n" % (atom.name, res, element, atom.type))
        
    def print_residue_bond(self, fp, index_1, index_2):
        
        fp.write("   <Bond from=\"%d\" to=\"%d\"/>\n" % (index_1, index_2))
        
    def print_residue(self, fp, res, residue, atoms, bonds):
        
        fp.write("  <Residue name=\"%s\">\n" % res)
        for atom in sorted(atoms.keys()):
            self.print_residue_atom(fp, res, atoms[atom])   
        for bond in bonds:
            self.print_residue_bond(fp, bond.atom1.idx, bond.atom2.idx)

        if residue.head != None:
            fp.write("   <ExternalBond from =\"%d\"/>\n" % residue.head.idx)           
        if residue.tail != None:
            fp.write("   <ExternalBond from =\"%d\"/>\n" % residue.tail.idx)      
        fp.write("  </Residue>\n")
        
    def print_residues(self, fp):
        
        fp.write(" <Residues>\n")
        for res in self.params.residues.keys():
            residue = self.params.residues[res]
            bonds = []
            for a in residue.atoms:
                bonds.extend(a.bonds)
            i = 0
            atoms = {}
            for atom in residue.atoms:
                atoms[atom.idx] = atom
            self.print_residue(fp, residue.name[1:], residue, atoms, bonds)
            
        fp.write(" </Residues>\n")
        
    def print_harmonic_bond_force(self, fp):
        
        fp.write(" <HarmonicBondForce>\n")
        bonds = []
        for res in self.params.residues.keys():
            residue = self.params.residues[res]
            for a in residue.atoms:
                bonds.extend(a.bonds)
        for bond in bonds:
            if bond.type != None:
                a1 = bond.atom1
                a2 = bond.atom2
                fp.write("   <Bond class1=\"%s-%s-%s\" class2=\"%s-%s-%s\" length=\"%s\" k=\"%s\"/>\n" % (a1.name, residue.name[1:], self.get_element(a1.name), a2.name, residue.name[1:], self.get_element(a2.name), bond.type.req, bond.type.k))
        fp.write(" </HarmonicBondForce>\n")
        
    def print_harmonic_angle_force(self, fp):
        
        fp.write(" <HarmonicAngleForce>\n")
        angles = []
        for res in self.params.residues.keys():
            residue = self.params.residues[res]
            for a in residue.atoms:
                angles.extend(a.angles)
        for angle in angles:
            if angle.type != None:
                a1 = angle.atom1
                a2 = angle.atom2
                a3 = angle.atom3
                fp.write("   <Angle class1=\"%s-%s-%s\" class2=\"%s-%s-%s\" class3=\"%s-%s-%s\" length=\"%s\" k=\"%s\"/>\n" % (a1.name, residue.name[1:], self.get_element(a1.name), a2.name, residue.name[1:], self.get_element(a2.name), a3.name, residue.name[1:], self.get_element(a3.name), angle.type.theteq, angle.type.k))
        fp.write(" </HarmonicAngleForce>\n")
        
    def print_periodic_torsion_force(self, fp):
        
        fp.write(" <PeriodicTorsionForce>\n")
        
        dihedrals = []
        for res in self.params.residues.keys():
            residue = self.params.residues[res]
            for a in residue.atoms:
                dihedrals.extend(a.dihedrals)
        for dihedral in dihedrals:
            if dihedral.type != None:
                a1 = dihedral.atom1
                a2 = dihedral.atom2
                a3 = dihedral.atom3
                a3 = dihedral.atom4
                #Here, and all others, classify the dihedrals and make one line for all periodicity values
                fp.write("   <Proper class1=\"%s-%s-%s\" class2=\"%s-%s-%s\" class3=\"%s-%s-%s\" class4=\"%s-%s-%s\" periodicity1=\"%d\" phase1=\"%s\" k1=\"%s\"/>\n" % (a1.name, residue.name[1:], self.get_element(a1.name), a2.name, residue.name[1:], self.get_element(a2.name), a3.name, residue.name[1:], self.get_element(a3.name), a4.name, residue.name[1:], self.get_element(a4.name), dihedral.type.per, dihedral.type.phase, dihedral.type.phi_k))

        
        impropers = []
        for res in self.params.residues.keys():
            residue = self.params.residues[res]
            for a in residue.atoms:
                impropers.extend(a.impropers)
        for improper in impropers:
            if improper.type != None:
                a1 = improper.atom1
                a2 = improper.atom2
                a3 = improper.atom3
                a3 = improper.atom4
                fp.write("   <Improper class1=\"%s-%s-%s\" class2=\"%s-%s-%s\" class3=\"%s-%s-%s\" class4=\"%s-%s-%s\" periodicity1=\"2\" phase1=\"%s\" k1=\"%s\"/>\n" % (a1.name, residue.name[1:], self.get_element(a1.name), a2.name, residue.name[1:], self.get_element(a2.name), a3.name, residue.name[1:], self.get_element(a3.name), a4.name, residue.name[1:], self.get_element(a4.name), improper.type.psi_eq, improper.type.psi_k))

        fp.write(" </PeriodicTorsionForce>\n")
            
    def print_atom_non_bonded_force(self, fp, index, charge, sigma, epsilon):
        
        fp.write("  <Atom type=\"%s\" charge=\"%f\" sigma=\"%f\" epsilon=\"%f\"/>\n" % (index, charge, sigma, epsilon))
        
    def print_pair_non_bonded_force(self, fp, index_1, index_2, attractive, repulsive):
        
        fp.write("  <Pair type1=\"%s\" type2=\"%s\" attractive=\"%s\" repulsive=\"%s\"/>\n" % (index_1, index_2, attractive, repulsive))
        
    def print_non_bonded_force(self, fp):
        
        fp.write(" <NonbondedForce coulomb14scale=\"%s\" lj14scale=\"%s\">\n" % ("1", "1"))
        for name in self.params.atom_types.keys():
            atom = self.params.atom_types[name]
            self.print_atom_non_bonded_force(fp, atom.name, atom.charge, atom.sigma, atom.epsilon)
            #self.print_pair_non_bonded_force(fp, params[0], params[1], params[2], params[3])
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
                
        
parser = CharmmForceFieldParser()
parser.parse_input_files(sys.argv[1:])
parser.print_ffxml("charmm.xml")
