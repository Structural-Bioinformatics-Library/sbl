#!/usr/bin/python

import os
import sys
import pdb

from SBL import SBL_pytools
from SBL_pytools import SBL_pytools as sblpyt

#i################################################################################
odir = "results-new"
sdirs = ["two-pc", "n-pc-two-proteins", "n-pc", "m-pc-n-proteins", "motifs"]



for sdir in sdirs:
    w = "%s/%s" % (odir, sdir)
    if not os.path.exists(w):
        os.system( ("mkdir -p %s" % w) )

# cmp proteins using aligner
#i################################################################################

def cmp_proteins_with_aligner(exe):
    ## 2.4 Comparing two polypeptide chains: two-pc
    osdir = "two-pc"
    cmd = "%s --pdb-file data/pdb_files/SFV-1RER.pdb --domain-labels data/spec_files/SFV.spec --chains A --pdb-file data/pdb_files/TBEV.pdb --domain-labels data/spec_files/TBEV.spec --chains A -d %s/%s -v -l --allow-incomplete-chains -p 3" % (exe,odir,osdir)
    os.system(cmd)

    ofn_apurva = "%s/%s/sbl-rmsd-flexible-proteins-apurva__labels_lrmsd.txt" % (odir,osdir)
    ofn_kpax = "%s/%s/sbl-rmsd-flexible-proteins-kpax__labels_lrmsd.txt" % (odir,osdir)
    sblpyt.show_log_file(ofn_apurva)


    ## 2.5 Comparing n polypeptide chains of two proteins: n-pc-two-proteins
    osdir = "n-pc-two-proteins"
    cmd = "%s --pdb-file data/pdb_files/SFV-1RER.pdb --domain-labels data/spec_files/SFV.spec --chains ABC --pdb-file data/pdb_files/TBEV.pdb --domain-labels data/spec_files/TBEV.spec --chains ABC -d %s/%s -v -l --allow-incomplete-chains -p 3" % (exe,odir,osdir)
    os.system(cmd)

    ofn_apurva = "%s/%s/sbl-rmsd-flexible-proteins-apurva__weighted_lrmsd.txt" % (odir,osdir)
    ofn_kpax = "%s/%s/sbl-rmsd-flexible-proteins-kpax__weighted_lrmsd.txt"  % (odir,osdir)


    ## 2.6 Comparing n polypeptide chains: n-pc
    osdir = "n-pc"
    cmd = "%s --pdb-file data/pdb_files/SFV-1RER.pdb --domain-labels data/spec_files/SFV.spec --chains A --pdb-file data/pdb_files/TBEV.pdb --domain-labels data/spec_files/TBEV.spec --chains A --pdb-file data/pdb_files/EFF1.pdb --domain-labels data/spec_files/EFF1.spec --chains A -d %s/%s -v -l --allow-incomplete-chains -p 3" % (exe,odir,osdir)
    os.system(cmd)

    ofn_apurva = "%s/%s/sbl-rmsd-flexible-proteins-apurva__weighted_lrmsd.txt" % (odir,osdir)
    ofn_kpax = "%s/%s/sbl-rmsd-flexible-proteins-kpax__weighted_lrmsd.txt" % (odir,osdir)

    ## 2.7 Comparing m polypeptide chains of n proteins: m-pc-n-proteins
    osdir = "m-pc-n-proteins"
    cmd = "%s --pdb-file data/pdb_files/SFV-1RER.pdb --domain-labels data/spec_files/SFV.spec --chains ABC --pdb-file data/pdb_files/TBEV.pdb --domain-labels data/spec_files/TBEV.spec --chains ABC --pdb-file data/pdb_files/EFF1.pdb --domain-labels data/spec_files/EFF1.spec --chains ABC --chain-mapping data/mapping.txt -d %s/%s -v -l --allow-incomplete-chains -p 3" % (exe,odir,osdir)
    os.system(cmd)


    ofn0_apurva = "%s/%s/sbl-rmsd-flexible-proteins-apurva__weighted_lrmsd_chain_0.txt" % (odir,osdir)
    ofn1_apurva = "%s/%s/sbl-rmsd-flexible-proteins-apurva__weighted_lrmsd_chain_1.txt" % (odir,osdir)
    ofn2_apurva = "%s/%s/sbl-rmsd-flexible-proteins-apurva__weighted_lrmsd_chain_2.txt" % (odir,osdir)

    ofn0_kpax = "%s/%s/sbl-rmsd-flexible-proteins-kpax__weighted_lrmsd_chain_0.txt" % (odir,osdir)
    ofn1_kpax = "%s/%s/sbl-rmsd-flexible-proteins-kpax__weighted_lrmsd_chain_1.txt" % (odir,osdir)
    ofn2_kpax = "%s/%s/sbl-rmsd-flexible-proteins-kpax__weighted_lrmsd_chain_2.txt" % (odir,osdir)


exe_kpax = "sbl-rmsd-flexible-proteins-kpax.exe"   # kpax
cmp_proteins_with_aligner(exe_kpax)

exe_apurva = "sbl-rmsd-flexible-proteins-apurva.exe" # apurva
cmp_proteins_with_aligner(exe_apurva)


# cmp proteins using motifs
#i################################################################################
def cmp_proteins_with_motifs():
    ## 4.2 Combined RMSD for structural motifs
    osdir = "motifs"
    exe = "sbl-rmsd-flexible-motifs.exe"
    cmd = "%s --pdb-file data/pdb_files/SFV-1RER.pdb --chains A --pdb-file data/pdb-files/RVFV.pdf --motif-file data/motifs.txt --allow-incomplete-chains -p 3 -d %s/%s -v -l" % (exe,odir,osdir)
    os.system(cmd)
