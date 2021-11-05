#!/usr/bin/env python3

from parmed.charmm import CharmmParameterSet

import re  #regular expressions 
import sys #misc system
import os
from optparse import OptionParser
import pdb
import numpy
import SBL

def collect_params(fname):

    fp = open(fname, 'r')
    params = []
    re_proper = re.compile(r'^\s*DIHEDRALS\s*$')
    re_improper = re.compile(r'^\s*IMPROPER\s*$')
    re_params = re.compile(r'^\s*(\w+)\s+(\w+)\s+(\w+)\s+(\w+)\s+(\-?\d+\.\d+)\s+(\d+)\s+(\d+\.\d+)\s*')
    is_proper = False
    for line in fp:
        if not is_proper:
            rem_proper = re_proper.search(line)
            if rem_proper:
                is_proper = True
            continue
        else:
            rem_improper = re_improper.search(line)
            if rem_improper:
                fp.close()
                return params
            rem_params = re_params.search(line)
            if rem_params:
                a1 = rem_params.group(1)
                a2 = rem_params.group(2)
                a3 = rem_params.group(3)
                a4 = rem_params.group(4)
                if (a1, a2, a3, a4) not in params:
                    params.append((a1, a2, a3, a4))

    fp.close()
    return params

def make_new_params(fname, new_fname, index, A1, A2, A3, A4):

    fp = open(fname, 'r')
    out = open(new_fname, 'w')

    re_proper = re.compile(r'^\s*DIHEDRALS\s*$')
    re_improper = re.compile(r'^\s*IMPROPER\s*$')
    re_params = re.compile(r'^\s*(\w+)\s+(\w+)\s+(\w+)\s+(\w+)\s+(\-?\d+\.\d+)\s+(\d+)\s+(\d+\.\d+)\s*')
    is_proper = False
    i = 0
    for line in fp:
        if not is_proper:
            rem_proper = re_proper.search(line)
            if rem_proper:
                is_proper = True
            out.write(line)
            continue
        else:
            rem_improper = re_improper.search(line)
            if rem_improper:
                is_proper = False
                out.write(line)
                continue
            rem_params = re_params.search(line)
            if rem_params:
                a1 = rem_params.group(1)
                a2 = rem_params.group(2)
                a3 = rem_params.group(3)
                a4 = rem_params.group(4)
                if a1 == A1 and a2 == A2 and a3 == A3 and a4 == A4:
                    out.write(line)
                else:
                    out.write("%s %s %s %s 0 1 0\n" % (a1, a2, a3, a4))
                i += 1
            else:
                out.write(line)

    fp.close()
    out.close()


def test_openmm(fname):
    os.system("/usr/bin/env python32 tests/energy.py %s tests/ala5_autopsf.psf tests/ala5_autopsf.pdb > openmm.txt" % fname)
    fp = open("openmm.txt")
    re_dihedral = re.compile(r"\'dihedral\',\s(\-?\d*\.?\d*e?\-?\d*),\s\'kCal\sper\smole\'")
    for line in fp:
        rem_dihedral = re_dihedral.search(line)
        if rem_dihedral:
            val = float(rem_dihedral.group(1))
            fp.close()
            return val

    return 0

def test_sbl(fname):
    os.system("/usr/bin/env python32 sbl-process-CHARMM-force-field.py toppar/top_all36_prot.rtf %s > parser.txt" % fname)
    os.system("../examples/Molecular_potential_energy/build/example_molecular_potential_energy.exe pdb.txt charmm.xml ala5.pdb charmm > sbl.txt")
    fp = open("sbl.txt")
    re_dihedral = re.compile(r"^(\-?\d*\.?\d*e?\-?\d*)\s\+\s(\-?\d*\.?\d*e?\-?\d*)\s\+\s(\-?\d*\.?\d*e?\-?\d*)\s\+\s(\-?\d*\.?\d*e?\-?\d*)\s\+\s(\-?\d*\.?\d*e?\-?\d*)\s=\s")
    for line in fp:
        rem_dihedral = re_dihedral.search(line)
        if rem_dihedral:
            val = float(rem_dihedral.group(3))
            fp.close()
            return val
    return 0
    

fname = sys.argv[1]
ext = os.path.splitext(fname)[1]
name = os.path.splitext(fname)[0]
params = collect_params(fname)

sum1 =  0
sum2 = 0
for i in range(len(params)):
    a1 = params[i][0]
    a2 = params[i][1]
    a3 = params[i][2]
    a4 = params[i][3]
    
    print("%s %s %s %s :" % (a1, a2, a3, a4))
    new_fname = name + "_" + a1 + "_" + a2 + "_" + a3 + "_" + a4 + ext
    make_new_params(fname, new_fname, i, a1, a2, a3, a4)
    d1 = test_openmm(new_fname)
    d2 = test_sbl(new_fname)
    if d1 == 0 and d2 == 0:
        continue
    else:
        print("OpenMM : %f" % d1)
        print("SBL : %f" % d2)
        print("Difference : %f" % abs(d1-d2))
        sum1 += d1
        sum2 += d2
print("Total :")
print("OpenMM : %f" % sum1)
print("SBL : %f" % sum2)
print("Difference : %f" % abs(sum1-sum2))
                
