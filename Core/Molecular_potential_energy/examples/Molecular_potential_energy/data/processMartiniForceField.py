#!/usr/bin/python

import re  #regular expressions 
import sys #misc system
import os
from optparse import OptionParser
import pdb
import SBL

section = None
atom_dict = {}
charges = {}



def open_section(section):
    
    if "atomtypes" in section:
        print(" <AtomTypes>")
    elif "nonbond_params" in section :
        print(" <NonbondedForce>")
        for index in charges:
            print("  <Atom type=\"%d\" charge=\"%s\" sigma=\"0.\" epsilon=\"0.\"/>" % (index, charges[index]))
            

def close_section(section):
    
    if section != None:
        if "atomtypes" in section:
            print(" </AtomTypes>")
        elif "nonbond_params" in section :
            print(" </NonbondedForce>")



    
print("<ForceField>")

for inputfile in sys.argv[1:] :
    for line in open(inputfile):
        
        rem_comment = re.search(r'^\s*;', line)
        if rem_comment:
            continue
        
        rem_section = re.search(r'^\s*\[\s*([^\s]+)\s*\]', line)
        if rem_section:

            close_section(section)
            section = rem_section.group(1)
            open_section(section)
                        
        elif section != None:
            if "atomtypes" in section :
                rem_params = re.search(r'^\s*([^\s]+)\s+([^\s]+)\s+([^\s]+)\s+([^\s]+)\s+([^\s]+)\s+([^\s]+)', line)
                if rem_params:
                    atom_type = rem_params.group(1)
                    mass = rem_params.group(2)
                    charge = rem_params.group(3)
                    ptype = rem_params.group(4)
                    c6 = rem_params.group(5)
                    c7 = rem_params.group(5)
                    index = len(atom_dict)
                    atom_dict[atom_type] = index
                    charges[index] = charge
                    print("  <Type name=\"%d\" class=\"%s\" element=\"%s\" mass=\"%s\"/>" % (index, atom_type, atom_type, mass))
            elif "nonbond_params" in section :
                rem_params = re.search(r'^\s*([^\s]+)\s+([^\s]+)\s+([^\s]+)\s+([^\s]+)\s+([^\s]+)', line)
                if rem_params:
                    type1 = rem_params.group(1)
                    type2 = rem_params.group(2)
                    funct = rem_params.group(3)
                    att = rem_params.group(4)
                    rep = rem_params.group(5)
                    print("  <Pair type1=\"%d\" type2=\"%d\" attractive=\"%s\" repulsive=\"%s\"/>" % (atom_dict[type1], atom_dict[type2], att, rep))

close_section(section)
print("</ForceField>")
