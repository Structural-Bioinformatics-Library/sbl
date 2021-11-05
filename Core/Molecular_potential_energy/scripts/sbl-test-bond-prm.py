#!/usr/bin/env python3

from parmed.charmm import CharmmParameterSet

import re  #regular expressions 
import sys #misc system
import os
from optparse import OptionParser
import pdb
import numpy
import SBL

def has_param(fname, A1, A2):

    fp = open(fname, 'r')

    re_bonds = re.compile(r'^\s*BONDS\s*$')
    re_params = re.compile(r'^\s*(\w+)\s+(\w+)\s+(\d+\.\d+)\s+(\d+\.\d+)\s*')
    is_bonds = False
    for line in fp:
        if not is_bonds:
            rem_bonds = re_bonds.search(line)
            if rem_bonds:
                is_bonds = True
            continue
        else:
            rem_params = re_params.search(line)
            if rem_params:
                a1 = rem_params.group(1)
                a2 = rem_params.group(2)
                K = rem_params.group(3)
                b0 = rem_params.group(4)
                if (a1 == A1 and a2 == A2) or (a2 == A1 and a1 == A2) :
                    fp.close()
                    return True

    fp.close()
    return False


def make_new_params(fname, new_fname, A1, A2):

    fp = open(fname, 'r')
    out = open(new_fname, 'w')

    re_bonds = re.compile(r'^\s*BONDS\s*$')
    re_params = re.compile(r'^\s*(\w+)\s+(\w+)\s+(\d+\.\d+)\s+(\d+\.\d+)\s*')
    is_bonds = False
    for line in fp:
        if not is_bonds:
            rem_bonds = re_bonds.search(line)
            if rem_bonds:
                is_bonds = True
            out.write(line)
            continue
        else:
            rem_params = re_params.search(line)
            if rem_params:
                a1 = rem_params.group(1)
                a2 = rem_params.group(2)
                K = rem_params.group(3)
                b0 = rem_params.group(4)
                if (a1 == A1 and a2 == A2) or (a2 == A1 and a1 == A2) :
                    out.write(line)
                else:
                    out.write("%s %s 0 0\n" % (a1, a2))
            else:
                out.write(line)

    fp.close()
    out.close()


def test_openmm(fname):
    print("From OpenMM")
    os.system("/usr/bin/env python32 tests/energy.py %s tests/ala5_autopsf.psf tests/ala5_autopsf.pdb" % fname)

def test_sbl(fname):
    print("From SBL")
    os.system("/usr/bin/env python32 sbl-process-CHARMM-force-field.py toppar/top_all36_prot.rtf %s" % fname)
    os.system("../examples/Molecular_potential_energy/build/example_molecular_potential_energy.exe pdb.txt charmm.xml ala5.pdb charmm")
    

atoms = ["NH1", "NH3", "H", "HC", "CT1", "HB1", "CT3", "HA3", "C", "CC", "O", "OC"]
fname = sys.argv[1]
ext = os.path.splitext(fname)[1]
name = os.path.splitext(fname)[0]

for i in range(len(atoms)):
    for j in range(len(atoms)):
        if j > i:
            A1 = atoms[i]
            A2 = atoms[j]
            if has_param(fname, A1, A2):
                print("Doing %s %s" % (A1, A2))
                new_fname = name + "_" + A1 + "_" + A2 + ext
                make_new_params(fname, new_fname, A1, A2)
                test_openmm(new_fname)
                test_sbl(new_fname)
                
