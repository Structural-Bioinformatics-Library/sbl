#!python3

import os
import sys

pdb_fn = sys.argv[1]
clusters_fn = sys.argv[2]

resids = []
with open(pdb_fn,'r') as pf:
    for line in pf:
        if line.startswith("ATOM") and line[13:15]=="CA":
            resid = line[22:26].strip()
            if resid in resids:
                print("WARNING: double CA", resid, file=sys.stderr)
                continue
            resids.append(line[22:26].strip())

clusters = []
original_spectrus = (clusters_fn.find("-labels.dat") != -1)

with open(clusters_fn,"r") as cf:
    for line in cf:
        if line.strip() and line[0] != "#":
            clusters.append(line.split()[1].strip() if original_spectrus else line.strip())

if len(resids) != len(clusters):
    print("ERROR", len(resids), len(clusters), file=sys.stderr)
cl_rid = {}
for i in range(len(resids)):
    if clusters[i] not in cl_rid:
        cl_rid[clusters[i]] = set()
    cl_rid[clusters[i]].add(resids[i])

print(cl_rid,file=sys.stderr)

print("mol new {0}".format(os.path.abspath(pdb_fn)))

for cl in cl_rid:
    if cl == "-":
        print("mol representation Lines 0.300000 12.000000 12.000000")
        print("mol color ColorID 32")
    else :
        print("mol representation Licorice 0.300000 12.000000 12.000000")
        print("mol color ColorID {0}".format(cl))

    print("mol selection {{resid {0}}}".format(" ".join(sorted(list(cl_rid[cl])))))
    print("mol material Opaque")
    print("mol addrep top")


