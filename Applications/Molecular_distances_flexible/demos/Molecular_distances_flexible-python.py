#!/usr/bin/python

# Prepare directories
#i################################################################################
import os
import sys
import pdb

from SBL import SBL_pytools
from SBL_pytools import SBL_pytools as sblpyt


odir = "results-new"
sdirs = ["n-pc-one-protein", "two-pc", "n-pc-two-proteins", "n-pc", "m-pc-n-proteins", "motifs"]

for sdir in sdirs:
    w = "%s/%s" % (odir, sdir)
    if not os.path.exists(w):
        os.system( ("mkdir -p %s" % w) )

# cmp proteins using aligner
#i################################################################################
## 2.4 Comparing n chains of one protein: "n-pc-one-protein"
def cmp_proteins_with_aligner_n_pc_one_protein(aligner, aligner_tag):

    osdir = "n-pc-one-protein"
    cmd = "%s --pdb-file data/pdb_files/SFV-1RER.pdb --domain-labels data/spec_files/SFV.spec --chains ABC -d %s/%s -v -l" % (aligner,odir,osdir)
    os.system(cmd)

    ofn = "%s/%s/sbl-rmsd-flexible-proteins-%s__weighted_lrmsd.txt" % (odir,osdir,aligner_tag)
    sblpyt.show_text_file(ofn)

aligner_kpax = "sbl-rmsd-flexible-proteins-kpax.exe"   # kpax
cmp_proteins_with_aligner_n_pc_one_protein(aligner_kpax, "kpax")

aligner_apurva = "sbl-rmsd-flexible-proteins-apurva.exe" # apurva
cmp_proteins_with_aligner_n_pc_one_protein(aligner_apurva, "apurva")



# cmp proteins using aligner
#i################################################################################
## 2.4 Comparing two polypeptide chains: two-pc
def cmp_proteins_with_aligner_two_pc(aligner, aligner_tag):

    osdir = "two-pc"
    cmd = "%s --pdb-file data/pdb_files/SFV-1RER.pdb --domain-labels data/spec_files/SFV.spec --chains A --pdb-file data/pdb_files/TBEV.pdb --domain-labels data/spec_files/TBEV.spec --chains A -d %s/%s -v -l --allow-incomplete-chains -p 3" % (aligner,odir,osdir)
    os.system(cmd)

    ofn = "%s/%s/sbl-rmsd-flexible-proteins-%s__labels_lrmsd.txt" % (odir,osdir,aligner_tag)
    sblpyt.show_text_file(ofn)

aligner_kpax = "sbl-rmsd-flexible-proteins-kpax.exe"   # kpax
cmp_proteins_with_aligner_two_pc(aligner_kpax, "kpax")

aligner_apurva = "sbl-rmsd-flexible-proteins-apurva.exe" # apurva
cmp_proteins_with_aligner_two_pc(aligner_apurva, "apurva")


#i################################################################################
## 2.5 Comparing n polypeptide chains of two proteins: n-pc-two-proteins
def cmp_proteins_with_aligner_n_pc_two_proteins(aligner, aligner_tag):

    osdir = "n-pc-two-proteins"
    cmd = "%s --pdb-file data/pdb_files/SFV-1RER.pdb --domain-labels data/spec_files/SFV.spec --chains ABC --pdb-file data/pdb_files/TBEV.pdb --domain-labels data/spec_files/TBEV.spec --chains ABC -d %s/%s -v -l --allow-incomplete-chains -p 3" % (aligner,odir,osdir)
    os.system(cmd)

    ofn = "%s/%s/sbl-rmsd-flexible-proteins-%s__weighted_lrmsd.txt" % (odir,osdir,aligner_tag)
    sblpyt.show_text_file(ofn)


aligner_kpax = "sbl-rmsd-flexible-proteins-kpax.exe"   # kpax
cmp_proteins_with_aligner_n_pc_two_proteins(aligner_kpax, "kpax")

aligner_apurva = "sbl-rmsd-flexible-proteins-apurva.exe" # apurva
cmp_proteins_with_aligner_n_pc_two_proteins(aligner_apurva, "apurva")


#i################################################################################
## 2.6 Comparing n polypeptide chains: n-pc
def cmp_proteins_with_aligner_n_pc(aligner, aligner_tag):
    osdir = "n-pc"
    cmd = "%s --pdb-file data/pdb_files/SFV-1RER.pdb --domain-labels data/spec_files/SFV.spec --chains A --pdb-file data/pdb_files/TBEV.pdb --domain-labels data/spec_files/TBEV.spec --chains A --pdb-file data/pdb_files/EFF1.pdb --domain-labels data/spec_files/EFF1.spec --chains A -d %s/%s -v -l --allow-incomplete-chains -p 3" % (aligner,odir,osdir)
    os.system(cmd)

    ofn = "%s/%s/sbl-rmsd-flexible-proteins-%s__weighted_lrmsd.txt" % (odir,osdir,aligner_tag)
    sblpyt.show_text_file(ofn)


aligner_kpax = "sbl-rmsd-flexible-proteins-kpax.exe"   # kpax
cmp_proteins_with_aligner_n_pc(aligner_kpax, "kpax")

aligner_apurva = "sbl-rmsd-flexible-proteins-apurva.exe" # apurva
cmp_proteins_with_aligner_n_pc(aligner_apurva, "apurva")


## 2.7 Comparing m polypeptide chains of n proteins: m-pc-n-proteins
def cmp_proteins_with_aligner_m_pc_n_chains(aligner, aligner_tag):
    osdir = "m-pc-n-proteins"
    cmd = "%s --pdb-file data/pdb_files/SFV-1RER.pdb --domain-labels data/spec_files/SFV.spec --chains ABC --pdb-file data/pdb_files/TBEV.pdb --domain-labels data/spec_files/TBEV.spec --chains ABC --pdb-file data/pdb_files/EFF1.pdb --domain-labels data/spec_files/EFF1.spec --chains ABC --chain-mapping data/mapping.txt -d %s/%s -v -l --allow-incomplete-chains -p 3" % (aligner,odir,osdir)
    os.system(cmd)

    ofn0 = "%s/%s/sbl-rmsd-flexible-proteins-%s__weighted_lrmsd_chain_0.txt" % (odir,osdir, aligner_tag)
    ofn1 = "%s/%s/sbl-rmsd-flexible-proteins-%s__weighted_lrmsd_chain_1.txt" % (odir,osdir, aligner_tag)
    ofn2 = "%s/%s/sbl-rmsd-flexible-proteins-%s__weighted_lrmsd_chain_2.txt" % (odir,osdir, aligner_tag)

    sblpyt.show_text_file(ofn0)
    sblpyt.show_text_file(ofn1)
    sblpyt.show_text_file(ofn2)

aligner_kpax = "sbl-rmsd-flexible-proteins-kpax.exe"   # kpax
cmp_proteins_with_aligner_m_pc_n_chains(aligner_kpax, "kpax")

aligner_apurva = "sbl-rmsd-flexible-proteins-apurva.exe" # apurva
cmp_proteins_with_aligner_m_pc_n_chains(aligner_apurva, "apurva")



# cmp proteins using motifs
#i################################################################################
def cmp_proteins_with_motifs():
    ## 4.2 Combined RMSD for structural motifs
    osdir = "motifs"
    aligner = "sbl-rmsd-flexible-motifs.exe"
    cmd = "%s --pdb-file data/pdb_files/SFV-1RER.pdb --chains A --pdb-file data/pdb-files/RVFV.pdf --motif-file data/motifs.txt --allow-incomplete-chains -p 3 -d %s/%s -v -l" % (aligner,odir,osdir)
    os.system(cmd)
