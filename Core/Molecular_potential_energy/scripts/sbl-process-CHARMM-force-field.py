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
                
    def parse_input_files(self, fnames):

        for fname in fnames:
            ext = os.path.splitext(fname)[1]
            if ext in ".str":
                print("Parsing stream file")
                self.params.read_stream_file(fname)
            elif ext in ".rtf" or ext in ".top":
                print("Parsing topology")
                self.params.read_topology_file(fname)
            elif ext in ".par" or ext in ".prm":
                self.params.read_parameter_file(fname)
                print("Parsing parameters")
                
        print("Parsed %d atom types in %d residues." % (len(self.params.atom_types), len(self.params.residues)))
        print("Parsed %d bond types, %d angle types, %d dihedrals and %d impropers." % (len(self.params.bond_types), len(self.params.angle_types), len(self.params.dihedral_types), len(self.params.improper_types)))
            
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
        
        fp.write(" <Type name=\"%s\" class=\"%s\" element=\"%s\" mass=\"%s\"/>\n" % (atype, atype, name, mass))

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
        added_bonds = []
        for a1 in self.params.atom_types:
            for a2 in self.params.atom_types:
                if (a1, a2) not in self.params.bond_types:
                    continue
                if (a1, a2) in added_bonds or (a2, a1) in added_bonds:
                    continue
            added_bonds.append((a1, a2))
            bond_type = self.params.bond_types[(a1, a2)]
            fp.write("   <Bond class1=\"%s\" class2=\"%s\" length=\"%s\" k=\"%s\"/>\n" % (a1, a2, bond_type.req, bond_type.k))
        fp.write(" </HarmonicBondForce>\n")
        
    def print_harmonic_angle_force(self, fp):
        
        fp.write(" <HarmonicAngleForce>\n")
        angles = []
        added_angles = []
        for res in self.params.residues.keys():
            residue = self.params.residues[res]
            for a in residue.atoms:
                angles.extend(a.angles)
        for angle in angles:
            a1 = angle.atom1
            a2 = angle.atom2
            a3 = angle.atom3
            if (a1.type, a2.type, a3.type) not in self.params.angle_types:
                continue
            if (a1.type, a2.type, a3.type) in added_angles or (a3.type, a2.type, a1.type) in added_angles:
                continue
            added_angles.append((a1.type, a2.type, a3.type))
            angle_type = self.params.angle_types[(a1.type, a2.type, a3.type)]
            fp.write("   <Angle class1=\"%s\" class2=\"%s\" class3=\"%s\" length=\"%s\" k=\"%s\"/>\n" % (a1.type, a2.type, a3.type, angle_type.theteq, angle_type.k))
        fp.write(" </HarmonicAngleForce>\n")
        
    def print_periodic_torsion_force(self, fp):
        
        fp.write(" <PeriodicTorsionForce>\n")
        
        dihedrals = []
        added_angles = []
        for res in self.params.residues.keys():
            residue = self.params.residues[res]
            for a in residue.atoms:
                dihedrals.extend(a.dihedrals)
        for dihedral in dihedrals:
            a1 = dihedral.atom1
            a2 = dihedral.atom2
            a3 = dihedral.atom3
            a4 = dihedral.atom4
            if (a1.type, a2.type, a3.type, a4.type) not in self.params.dihedral_types:
                continue
            if (a1.type, a2.type, a3.type, a4.type) in added_angles or (a4.type, a3.type, a2.type, a1.type) in added_angles:
                continue
            
            added_angles.append((a1.type, a2.type, a3.type, a4.type))
            dihedral_type = self.params.dihedral_types[(a1.type, a2.type, a3.type, a4.type)]
            
            #Here, and all others, classify the dihedrals and make one line for all periodicity values
            fp.write("   <Proper class1=\"%s\" class2=\"%s\" class3=\"%s\" class4=\"%s\" periodicity1=\"%d\" phase1=\"%s\" k1=\"%s\"/>\n" % (a1.type, a2.type, a3.type, a4.type, dihedral_type.per, dihedral_type.phase, dihedral_type.phi_k))

        
        impropers = []
        added_angles = []
        for res in self.params.residues.keys():
            residue = self.params.residues[res]
            for a in residue.atoms:
                impropers.extend(a.impropers)
        for improper in impropers:
            a1 = improper.atom1
            a2 = improper.atom2
            a3 = improper.atom3
            a4 = improper.atom4
            
            if (a1.type, a2.type, a3.type, a4.type) not in self.params.improper_types:
                continue
            if (a1.type, a2.type, a3.type, a4.type) in added_angles or (a1.type, a2.type, a4.type, a3.type) in added_angles or  (a1.type, a3.type, a2.type, a4.type) in added_angles or (a1.type, a3.type, a4.type, a2.type) in added_angles or (a1.type, a4.type, a2.type, a3.type) in added_angles or (a1.type, a4.type, a3.type, a2.type) in added_angles :
                continue
            
            added_angles.append((a1.type, a2.type, a3.type, a4.type))
            improper_type = self.params.improper_types[(a1.type, a2.type, a3.type, a4.type)]
            
            fp.write("   <Improper class1=\"%s\" class2=\"%s\" class3=\"%s\" class4=\"%s\" periodicity1=\"2\" phase1=\"%s\" k1=\"%s\"/>\n" % (a1.type, a2.type, a3.type, a4.type, improper_type.psi_eq, improper_type.psi_k))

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
