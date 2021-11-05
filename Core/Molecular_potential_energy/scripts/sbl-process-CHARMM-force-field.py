#!/usr/bin/env python3

from parmed.charmm import CharmmParameterSet
from parmed.charmm import CharmmPsfFile
from parmed.openmm import OpenMMParameterSet

import re  #regular expressions 
import sys #misc system
import os
from optparse import OptionParser
import pdb
import numpy
import SBL

class CharmmForceFieldParser:

    def __init__(self):

        self.params = CharmmParameterSet()
        self.struct = None
        self.name_to_index = {}
        
    #############################################################
                
    def parse_input_files(self, fnames):

        for fname in fnames:
            ext = os.path.splitext(fname)[1]
            if ext in ".str":
                #print("Parsing stream file")
                self.params.read_stream_file(fname)
            elif ext in ".psf":
                #print("Parsing structure")
                self.struct = CharmmPsfFile(fname)
            elif ext in ".rtf" or ext in ".top":
                #print("Parsing topology")
                self.params.read_topology_file(fname)
            elif ext in ".par" or ext in ".prm":
                self.params.read_parameter_file(fname)
                #print("Parsing parameters")
                
        print("Parsed %d atom types in %d residues." % (len(self.params.atom_types), len(self.params.residues)))
        print("Parsed %d bond types, %d angle types, %d dihedrals and %d impropers." % (len(self.params.bond_types), len(self.params.angle_types), len(self.params.dihedral_types), len(self.params.improper_types)))

        i = 0
        for name in self.params.atom_types.keys():
            atom = self.params.atom_types[name]
            self.name_to_index[name] = i
            i += 1
            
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
        
        fp.write(" <Type name=\"%d\" class=\"%s\" element=\"%s\" mass=\"%s\"/>\n" % (self.name_to_index[atype], atype, name, mass))

    def print_atom_types(self, fp):
        
        fp.write(" <AtomTypes>\n")
        for name in self.params.atom_types.keys():
            atom = self.params.atom_types[name]
            element = self.get_element(name)
            self.print_atom_type(fp, element, name, atom._idx, atom.mass)
        fp.write(" </AtomTypes>\n")
        
    def print_residue_atom(self, fp, res, atom_name, atom_type):

        #Uniquely identify an atom in a residue by adding to him the
        #residue name and its index
        element = self.get_element(atom_name)

        #Patch : HN is the atom name attached to the N terminal, while
        #it is simply called H in other nomenclatures. We stick to H
        #rather than HN. 
        name = atom_name
        if name in "HN" and "HN" in name:
            name = "H"
        
        fp.write("   <Atom name=\"%s\" type=\"%d\"/>\n" % (name, self.name_to_index[atom_type]))
        
    def print_residue_bond(self, fp, index_1, index_2):
        
        fp.write("   <Bond from=\"%d\" to=\"%d\"/>\n" % (index_1, index_2))
                
    def print_residue(self, fp, res, residue, atoms, bonds, is_nter = False, is_cter = False):

        if is_nter:
            fp.write("  <Residue name=\"N%s\">\n" % res)
        elif is_cter:
            fp.write("  <Residue name=\"C%s\">\n" % res)
        else:
            fp.write("  <Residue name=\"%s\">\n" % res)
        n_index = 0
        max_index = 0
        for atom in sorted(atoms.keys()):
            if atoms[atom].name in "N":
                n_index = atoms[atom].idx
            if max_index < atoms[atom].idx:
                max_index = atoms[atom].idx
            if is_nter:
                if atoms[atom].name in "N":
                    self.print_residue_atom(fp, "N" + res, "N", "NH3")
                elif atoms[atom].name in "HN":
                    self.print_residue_atom(fp, "N" + res, "H1", "HC")
                    self.print_residue_atom(fp, "N" + res, "H2", "HC")
                    self.print_residue_atom(fp, "N" + res, "H3", "HC")
                else:
                    self.print_residue_atom(fp, res, atoms[atom].name, atoms[atom].type)
            elif is_cter:
                if atoms[atom].name in "C":
                    self.print_residue_atom(fp, "C" + res, "C", "CC")
                elif atoms[atom].name in "O":
                    self.print_residue_atom(fp, "C" + res, "O", "OC")
                    self.print_residue_atom(fp, "C" + res, "OXT", "OC")
                else:
                    self.print_residue_atom(fp, res, atoms[atom].name, atoms[atom].type)
            else:
                self.print_residue_atom(fp, res, atoms[atom].name, atoms[atom].type)
                    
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
            self.print_residue(fp, residue.name, residue, atoms, bonds)
            self.print_residue(fp, residue.name, residue, atoms, bonds, True, False)
            self.print_residue(fp, residue.name, residue, atoms, bonds, False, True)
        
        fp.write(" </Residues>\n")
        
    def print_harmonic_bond_force(self, fp):
        
        fp.write(" <HarmonicBondForce>\n")
        for bond in self.params.bond_types:
            bond_type = self.params.bond_types[bond]
            classes = []
            for i in range(2):
                classes.append(bond[i])
                if classes[-1] in "X":
                    classes[-1] = ""
            #Multiply the force constant by 2 since our formula is divided it by 2, while it is not the case for CHARMM.
            fp.write("   <Bond class1=\"%s\" class2=\"%s\" length=\"%s\" k=\"%s\"/>\n" % (classes[0], classes[1], bond_type.req, bond_type.k*2))
        fp.write(" </HarmonicBondForce>\n")
        
    def print_harmonic_angle_force(self, fp):
        
        fp.write(" <HarmonicAngleForce>\n")
        for angle in self.params.angle_types:
            angle_type = self.params.angle_types[angle]
            classes = []
            for i in range(3):
                classes.append(angle[i])
                if classes[-1] in "X":
                    classes[-1] = ""
            fp.write("   <Angle class1=\"%s\" class2=\"%s\" class3=\"%s\" angle=\"%s\" k=\"%s\"/>\n" % (classes[0], classes[1], classes[2], angle_type.theteq, 2*angle_type.k))
        fp.write(" </HarmonicAngleForce>\n")
        
    def print_Urey_Bradley_force(self, fp):
        
        fp.write(" <UreyBradleyForce>\n")
        for angle in self.params.urey_bradley_types:
            angle_type = self.params.urey_bradley_types[angle]
            classes = []
            for i in range(3):
                classes.append(angle[i])
                if classes[-1] in "X":
                    classes[-1] = ""
            fp.write("   <Angle class1=\"%s\" class2=\"%s\" class3=\"%s\" b0=\"%s\" k=\"%s\"/>\n" % (classes[0], classes[1], classes[2], angle_type.req, angle_type.k))
        fp.write(" </UreyBradleyForce>\n")
                
    def print_periodic_torsion_force(self, fp):
        
        fp.write(" <PeriodicTorsionForce>\n")
        
        #Here, and all others, classify the dihedrals and make one line for all periodicity values
        for dihedral in self.params.dihedral_types:
            dihedral_types = self.params.dihedral_types[dihedral]
            classes = []
            for i in range(4):
                classes.append(dihedral[i])
                if classes[-1] in "X":
                    classes[-1] = ""
            fp.write("   <Proper class1=\"%s\" class2=\"%s\" class3=\"%s\" class4=\"%s\"" % (classes[0], classes[1], classes[2], classes[3]))
            for i in range(len(dihedral_types)):
                fp.write(" periodicity%d=\"%d\" phase%d=\"%s\" k%d=\"%s\"" % (i+1, dihedral_types[i].per, i+1, dihedral_types[i].phase, i+1, dihedral_types[i].phi_k))
            fp.write("/>\n")

        for improper in self.params.improper_types:
            improper_type = self.params.improper_types[improper]
            classes = []
            for i in range(4):
                classes.append(improper[i])
                if classes[-1] in "X":
                    classes[-1] = ""
            fp.write("   <Improper class1=\"%s\" class2=\"%s\" class3=\"%s\" class4=\"%s\" periodicity1=\"2\" phase1=\"%s\" k1=\"%f\"/>\n" % (classes[0], classes[1], classes[2], classes[3], improper_type.psi_eq, float(improper_type.psi_k)/2.))
            
        fp.write(" </PeriodicTorsionForce>\n")
                
    def print_cmap_force(self, fp):
        
        fp.write(" <CMapForce>\n")
        
        #Here, and all others, classify the dihedrals and make one line for all periodicity values
        for cmap in self.params.cmap_types:
            cmap_type = self.params.cmap_types[cmap]
            print(cmap, len(cmap_type.grid))
            classes = []
            for i in range(8):
                classes.append(cmap[i])
                if classes[-1] in "X":
                    classes[-1] = ""
            fp.write("   <Dihedrals class1=\"%s\" class2=\"%s\" class3=\"%s\" class4=\"%s\" class5=\"%s\" class6=\"%s\" class7=\"%s\" class8=\"%s\" resolution=\"%d\"" % (classes[0], classes[1], classes[2], classes[3], classes[4], classes[5], classes[6], classes[7], cmap_type.resolution))
            for i in range(cmap_type.resolution):
                for j in range(cmap_type.resolution):
                    n = i + j*cmap_type.resolution
                    fp.write(" grid%d-%d=\"%f\"" % (i+1, j+1, cmap_type.grid[n]))
            fp.write("/>\n")

        fp.write(" </CMapForce>\n")
        
    def print_atom_non_bonded_force(self, fp, index, charge, sigma, epsilon):
        
        fp.write("  <Atom type=\"%s\" charge=\"%f\" sigma=\"%f\" epsilon=\"%f\"/>\n" % (index, charge, sigma, epsilon))
        
    def print_non_bonded_force(self, fp):
        
        fp.write(" <NonbondedForce coulomb14scale=\"%f\" lj14scale=\"%f\">\n" % (0.8333, 1.))
        #fp.write(" <NonbondedForce coulomb14scale=\"%f\" lj14scale=\"%f\">\n" % (self.params.default_scee, self.params.default_scnb))
        for atom in self.params.atom_types:
            atom_type = self.params.atom_types[atom]
            #Patch : the division of sigma is coming from a factor 2
            #added in the parmed library for sigma.            
            self.print_atom_non_bonded_force(fp, self.name_to_index[atom_type.name], atom_type.charge, atom_type.sigma, atom_type.epsilon)
                            
        fp.write(" </NonbondedForce>\n")
                
    def print_ffxml(self, fname):

        """
        OpenMMParameterSet(self.params).write(fname)
        
        """
        fp = open(fname, 'w')
        fp.write("<ForceField>\n")

        self.print_atom_types(fp)
        self.print_residues(fp)
        self.print_harmonic_bond_force(fp)
        self.print_harmonic_angle_force(fp)
        self.print_Urey_Bradley_force(fp)
        self.print_periodic_torsion_force(fp)
        self.print_cmap_force(fp)        
        self.print_non_bonded_force(fp)

        
        fp.write("</ForceField>\n")
        fp.close()
        
    #############################################################
                
print("WARNING : PARMED IS SORTING ATOM TYPES IN IMPROPER ANGLES (line 559 in parmed/charmm/parameters.py)")
parser = CharmmForceFieldParser()
parser.parse_input_files(sys.argv[1:])
parser.print_ffxml("charmm.xml")
