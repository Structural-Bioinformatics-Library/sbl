#! /usr/bin/python

from __future__ import division
import sys
import os
import signal
import math
import random


# euclidean distance between points with cartesian coordinates 
def get_dist(p1, p2):
    cur_sum = 0
    # for each coordinate
    for i in range(len(p1)):
        cur_sum += (p1[i] - p2[i]) ** 2
    return math.sqrt(cur_sum)

# internal distance RMSD between two point clouds
def compute_rmsd_d(c1, c2):
    cur_sum = 0
    # for each pair of points in a partner
    for i in range(len(c1)):
        for j in range(i + 1, len(c1)):
            # internal distances
            dist1 = get_dist(c1[i], c1[j])
            dist2 = get_dist(c2[i], c2[j])
            cur_sum += (dist1 - dist2) ** 2
    cur_sum /= 0.5 * len(c1) * (len(c1) - 1)
    return math.sqrt(cur_sum)

def print_res():
    res_fh.write("MAX:\n %s %s %s %s\n  %s\n  %s\n\n" % (max_ratio, max_rmsd_d, max_l_rmsd_c, len(max_mol_1), max_mol_1, max_mol_2))
    res_fh.write("MIN:\n %s %s %s %s\n  %s\n  %s\n\n" % (min_ratio, min_rmsd_d, min_l_rmsd_c, len(min_mol_1), min_mol_1, min_mol_2))
    res_fh.close()

def signal_handler(signal, frame):
        print("Ending program ...")
        print_res()
        sys.exit(0)

signal.signal(signal.SIGINT, signal_handler)

grid_size = 1000
nb_examples = 1000000
# 3: short cdrs, 1000: ~90th percentile of proteins size
nb_atom_lims = (3, 1500)
fn_both = "both.txt"
res_fn = "results.txt"
dummy_fn = "lrmsd_std_out.txt"
lrmsd_c_fn = "all_distances.txt"
lrmsd_c_exec = "/user/smarille/home/projects/proj-soft/sbl/Core/Molecular_distances/src/Molecular_distances/sbl-lrmsd-all-distances.exe --points-file "

res_fh = open(res_fn, "w")

min_ratio = 100000
max_ratio = 0

max_rmsd_d = 0
max_l_rmsd_c = 0
min_rmsd_d = 0
min_l_rmsd_c = 0

max_mol_1 = []
max_mol_2 = []
min_mol_1 = []
min_mol_2 = []

for i in range(nb_examples):
    mol1 = []
    mol2 = []
    fh_both = open(fn_both, "w")
    nb_atoms = random.randint(nb_atom_lims[0], nb_atom_lims[1])
    
    sys.stdout.write("Current conformation (%s points): %s   \r" % (nb_atoms, i))
    sys.stdout.flush()

    for j in range(nb_atoms):
        coords1 = tuple([random.random() * grid_size for x in range(3)])
        coords2 = tuple([random.random() * grid_size for x in range(3)])
        mol1.append(coords1)
        mol2.append(coords2)

    nb_val = nb_atoms * 3
    fh_both.write("%s " % nb_val)
    for elt in mol1:
        fh_both.write("%s %s %s " % elt)
    fh_both.write("\n")
    fh_both.write("%s " % nb_val)
    for elt in mol2:
        fh_both.write("%s %s %s " % elt)
    fh_both.write("\n")
    fh_both.close()

    rmsd_d = compute_rmsd_d(mol1, mol2)
    
    os.system("%s %s > %s" % (lrmsd_c_exec, fn_both, dummy_fn))
    lrmsd_c_fh = open(lrmsd_c_fn, "r")
    l_rmsd_c = lrmsd_c_fh.readline().strip().split(" ")[2]
    lrmsd_c_fh.close()

    ratio = rmsd_d / float(l_rmsd_c)
    if ratio > max_ratio:
        max_ratio = ratio
        max_rmsd_d = rmsd_d
        max_l_rmsd_c = l_rmsd_c
        max_mol_1 = mol1
        max_mol_2 = mol2
        #res_fh.write("MAX: %s %s %s\n  %s\n  %s\n" % (ratio, rmsd_d, l_rmsd_c, mol1, mol2))
    elif ratio < min_ratio:
        min_ratio = ratio
        min_rmsd_d = rmsd_d
        min_l_rmsd_c = l_rmsd_c
        min_mol_1 = mol1
        min_mol_2 = mol2
        #res_fh.write("MIN: %s %s %s\n  %s\n  %s\n" % (ratio, rmsd_d, l_rmsd_c, mol1, mol2))

print_res()
            
        
    
