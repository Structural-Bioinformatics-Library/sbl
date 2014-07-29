#! /usr/bin/python

import random

# Generates an artificial example consisting in on H and on L chain
# which are 3*3*2 atoms squares. Each 3*2 line is a CDR. The Ag
# consists of 3*6*1 atoms.  The distance between atoms is the
# parameter here.  Each atom is a carbon (radius = 1.7) and its radius
# will be increases by 1.4 in intervor.  Therefore the maximum
# distance for two atoms to be in contact is 2*3.1=6.2

# add random fluctuations to atoms coordinates 
jitter = False
jitter_size = 0.01
# Distance between the atoms. Note that in real molecules, there is no
# void between the solvent accessible surface (SAS) of atoms so do not
# choose something too large. Typically the radius of a carbon atom is
# 1.7 A and 1.4 A are added to this radius for the SAS model.
dist = 6.1
# Residue numbers so tat the atoms are part of the CDRs
cdr1 = (27, 28, 29, 30, 31, 32)
cdr2 = (56, 57, 58, 59, 60, 61)
cdr3 = (105, 106, 107, 108, 109, 110)
cdrs = (cdr1, cdr2, cdr3)
chains = ("H", "L")
x = y = z = 0

# serial_number
atom_sn = 1

for chain in chains:
    for cdr in cdrs:
        y = z = 0
        for n in cdr:
            # right align
            nstr = " " * (3 - len(str(n))) + str(n)
            atom_sn_str = " " * (5 - len(str(atom_sn))) + str(atom_sn)
            if jitter:
                # round so that the number fits in 8 columns
                xj = abs(round(x + (random.random() - 0.5) * 2 * jitter_size, 4))
                yj = abs(round(y + (random.random() - 0.5) * 2 * jitter_size, 4))
                zj = abs(round(z + (random.random() - 0.5) * 2 * jitter_size, 4))
                xstr = " " * (3 - len(str(int(xj)))) + "%0.4f" % xj
                ystr = " " * (3 - len(str(int(yj)))) + "%0.4f" % yj
                zstr = " " * (3 - len(str(int(zj)))) + "%0.4f" % zj
            else:
                xstr = " " * (3 - len(str(int(x)))) + "%0.4f" % x
                ystr = " " * (3 - len(str(int(y)))) + "%0.4f" % y
                zstr = " " * (3 - len(str(int(z)))) + "%0.4f" % z
            print("ATOM  %s  CA  GLY %s %s    %s%s%s     1     1           C    " % \
                  (atom_sn_str, chain, nstr, xstr, ystr, zstr))
            y += dist
            if y > 2 * dist:
                y = 0
                z += dist
            atom_sn += 1
        x += dist

x = y = 0
z = 2 *  dist
for n in range(1, 19):
     # right align
        nstr = " " * (3 - len(str(n))) + str(n)
        atom_sn_str = " " * (5 - len(str(atom_sn))) + str(atom_sn)
        if jitter:
            # round so that the number fits in 8 columns
            xj = abs(round(x + (random.random() - 0.5) * 2 * jitter_size, 4))
            yj = abs(round(y + (random.random() - 0.5) * 2 * jitter_size, 4))
            zj = abs(round(z + (random.random() - 0.5) * 2 * jitter_size, 4))
            xstr = " " * (3 - len(str(int(xj)))) + "%0.4f" % xj
            ystr = " " * (3 - len(str(int(yj)))) + "%0.4f" % yj
            zstr = " " * (3 - len(str(int(zj)))) + "%0.4f" % zj
        else:
            xstr = " " * (3 - len(str(int(x)))) + "%0.4f" % x
            ystr = " " * (3 - len(str(int(y)))) + "%0.4f" % y
            zstr = " " * (3 - len(str(int(z)))) + "%0.4f" % z
        print("ATOM  %s  CA  GLY A %s    %s%s%s     1     1           C    " % \
              (atom_sn_str, nstr, xstr, ystr, zstr))
        x += dist
        if x > 5 * dist:
            x = 0
            y += dist
        atom_sn += 1

