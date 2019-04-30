#!/usr/bin/python

import os
import sys

#i################################################################################
odir = "results-new"
sdirs = ["motifs",   "npnc",   "nponec", "onepnc", "twopnc", "twoponec"]

for sdir in sdirs:
    w = "%s/%s" % (odir, sdir)
    if not os.path.exists(w):
        os.system( ("mkdir %s" % w) )

# cmp proteins using aligner
#i################################################################################

def cmp_proteins_with_aligner(exe):
    ## 2.4 Comparing two polypeptide chains
    cmd = "%s --pdb-file data/pdb_files/SFV-1RER.pdb --domain-labels data/spec_files/SFV.spec --chains A --pdb-file data/pdb_files/TBEV.pdb --domain-labels data/spec_files/TBEV.spec --chains A -d %s/twoponec -v -l --allow-incomplete-chains -p 3" % (exe,odir)
    os.system(cmd)

    ## 2.5 Comparing n chains of two proteins
    cmd = "%s --pdb-file data/pdb_files/SFV-1RER.pdb --domain-labels data/spec_files/SFV.spec --chains ABC --pdb-file data/pdb_files/TBEV.pdb --domain-labels data/spec_files/TBEV.spec --chains ABC -d %s/twoponec -v -l --allow-incomplete-chains -p 3" % (exe,odir)
    os.system(cmd)
    ## 2.6 Comparing n polypeptide chains
    cmd = "%s --pdb-file data/pdb_files/SFV-1RER.pdb --domain-labels data/spec_files/SFV.spec --chains A --pdb-file data/pdb_files/TBEV.pdb --domain-labels data/spec_files/TBEV.spec --chains A --pdb-file data/pdb_files/EFF1.pdb --domain-labels data/spec_files/EFF1.spec --chains A -d %s/nponec -v -l --allow-incomplete-chains -p 3" % (exe,odir)
    os.system(cmd)
    ## 2.7 Comparing m chains of n proteins
    cmd = "%s --pdb-file data/pdb_files/SFV-1RER.pdb --domain-labels data/spec_files/SFV.spec --chains ABC --pdb-file data/pdb_files/TBEV.pdb --domain-labels data/spec_files/TBEV.spec --chains ABC --pdb-file data/pdb_files/EFF1.pdb --domain-labels data/spec_files/EFF1.spec --chains ABC --chain-mapping data/mapping.txt -d %s/npnc -v -l --allow-incomplete-chains -p 3" % (exe,odir)
    os.system(cmd)


exe_kpax = "sbl-rmsd-flexible-proteins-kpax.exe"   # kpax
cmp_proteins_with_aligner(exe_kpax)

exe_apurva = "sbl-rmsd-flexible-proteins-apurva.exe" # apurva
cmp_proteins_with_aligner(exe_apurva)


# cmp proteins using motifs
#i################################################################################
def cmp_proteins_with_motifs():
    ## 4.2 Combined RMSD for structural motifs
    exe = "sbl-rmsd-flexible-motifs.exe"
    cmd = "%s --pdb-file data/pdb_files/SFV-1RER.pdb --chains A --pdb-file data/pdb-files/RVFV.pdf --motif-file data/motifs.txt --allow-incomplete-chains -p 3 -d %s/motifs -v -l" % (exe,odir)
    os.system(cmd)
