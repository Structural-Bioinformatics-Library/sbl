#! /usr/bin/python

from __future__ import division
import sys
import os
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

grid_size = 1000
nb_examples = 1000000
# 3: short cdrs, 1000: ~90th percentile of proteins size
nb_atom_lims = (3, 1500)
fn_both = "both.txt"
res_fn = "results.txt"
dummy_fn = "lrmsd_std_out.txt"
lrmsd_c_fn = "all_distances.txt"
lrmsd_c_exec = "/user/smarille/home/projects/proj-soft/sbl/Core/Molecular_distances/src/Molecular_distances/sbl-lrmsd-all-distances.exe --points-file "

res_fh = open(res_fn, "a")

res_fh.write("rmsd_d lrmsd_c\n")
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

    res_fh.write("%s %s\n" % (rmsd_d, l_rmsd_c))
res_fh.close()        
            
            
            
        
    
