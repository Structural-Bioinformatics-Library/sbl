# Overview of sections
# i################################################################################
# Generic commands used throughout
# Comparison with ecod
# Sars-Cov-2
# AcrB
# DB of molecular motions
# KO cases
# Command for the notebook

# i################################################################################
# debug
# i################################################################################

sbl-spectrus-run.py --pdb-fpath debug/4ntz.pdb --load-chains A
sbl-spectrus-run.py --pdb-fpath debug/4ntz.pdb --load-chains A --stiffness-ncov 2

sbl-spectrus-run.py --pdb-fpath debug/4w5h.pdb --load-chains A


sbl-spectrus.exe --kmin 2 --kmax 10 --ncov-max-dist 9 --sim-max-dist 9 --mode DM --filename 4ntz.pdb --load-chains A --stiffness-cov 10 --stiffness-ncov 1 --stiffness-hbond 5 --output-dir 4ntz_DM_10_1_5
sbl-spectrus.exe --kmin 2 --kmax 10 --ncov-max-dist 8 --sim-max-dist 10 --mode DM --filename 4w5h.pdb --load-chains A --stiffness-cov 10 --stiffness-ncov 1 --stiffness-hbond 5 --output-dir 4w5h_DM_10_1_5

# i################################################################################
# Generic commands used throughout
# i################################################################################
sbl-pdb-align.py -f  --chains A A
./sbl-spectrus-run.py --msa-fpath --structures-fpath
sbl-kpax-iterative-alignment.exe -f  -f --load-chains A --load-chains A -v 2
sbl-rmsd-flexible-proteins-kpax.exe...
sbl-rmsd-flexible-proteins-kpax.exe  -f xxx.pdb --domain-labels results_1ggg-1wdn.fasta_DM_10_1_5/domains-1ggg-A-k2.spec --load-chains A -f xxx.pdb --domain-labels results_1ggg-1wdn.fasta_DM_10_1_5/domains-1wdn-A-k2.spec --load-chains A

# i################################################################################
# Comparison with ecod
# i################################################################################
# Download the domain database (one file txt)
#  wget http://prodata.swmed.edu/ecod/distributions/ecod.latest.domains.txt -> in prod

# ii###############################################################################
# D_family_matching

# Run AcrB mode MSA (see section below)
python3 sblprod-extract-domains.py results_4zit_ABC.fasta_DM_10_1_5/spectrus-clustering-4zit-A-k9.txt 4zit.pdb A

# Run mode DM
sbl-spectrus.exe --mode DM -f $SBL_DIR/Applications/Spectrus/data/datasets/benchmark-DM-mode/7kgq.pdb --load-chains A -r results-7kgq
spectrus.exe --mode DM -f $SBL_DIR/Applications/Spectrus/data/datasets/benchmark-DM-mode/1l96.pdb --load-chains A -r results-1l96
sbl-spectrus.exe --mode DM -f $SBL_DIR/Applications/Spectrus/data/datasets/benchmark-DM-mode/4ldb.pdb --load-chains A -r results-4ldb

# spectrus finds 2 domains, ecod 1. There are visibly 2 domains...
sblprod-extract-domains.py test_DM_mode/results-1l96/spectrus-clustering-1l96-A-k2.txt ../data/datasets/benchmark-DM-mode/1l96.pdb A
SPECTRUS [[['1', '73']], [['74', '162']]]
ECOD [[['1', '162']]]

# spectrus finds 3 domains, ecod 2 that correspond to spectrus's 1 and 2+3
sblprod-extract-domains.py test_DM_mode/results-4ldb/spectrus-clustering-4ldb-A-k3.txt ../data/datasets/benchmark-DM-mode/4ldb.pdb A
SPECTRUS [[['44', '187']], [['188', '191'], ['231', '296']], [['192', '221'], ['297', '319']]]
ECOD [[['194', '319']], [['44', '193']]]

# Easy case, almost perfect
sblprod-extract-domains.py test_DM_mode/results-7kgq/spectrus-clustering-7kgq-A-k2.txt ../data/datasets/benchmark-DM-mode/7kgq.pdb A
SPECTRUS [[['1', '175']], [['176', '276']]]
ECOD [[['182', '276']], [['1', '181']]]

# i################################################################################
# Sars-Cov-2
# i################################################################################

sbl-pdb-align.py -f xx.pdb yy.pdb --chains A A
./sbl-spectrus-run.py --msa-fpath --structures-fpath

 sbl-rmsd-flexible-proteins-kpax.exe  -f 7A93.pdb --domain-labels results_7A93-7A93.fasta_DM_10_1_5/domains-7A93-A-k2.spec --load-chains A -f 7A93.pdb --domain-labels results_7A93-7A93.fasta_DM_10_1_5/domains-7A93-A-k2.spec -f 7A93.pdb --domain-labels results_7A93-7A93.fasta_DM_10_1_5/domains-7A93-C-k2.spec --load-chains C -f 7A93.pdb --domain-labels results_7A93-7A93.fasta_DM_10_1_5/domains-7A93-C-k2.spec

todo sbl-rmsd-flexible-proteins-kpax.exe...



* lRMSD for the id alignment using 300 residues: 50.80
* Spectrus mode MSA: valid length and alignment length are  343 1341 residues


## 7A93.pdb chains A and C: open and closed conformations of the RBD
sbl-pdb-align.py -f 7A93.pdb 7A93.pdb --chains A C
./sbl-spectrus-run.py --msa-fpath  7A93-7A93.fasta --structures-fpath  7A93-7A93.txt
sbl-kpax-iterative-alignment.exe -f 7A93.pdb --load-chains A -f 7A93.pdb --load-chains C  -v 2

sbl-rmsd-flexible-proteins-kpax.exe  -f 7A93.pdb --domain-labels results_7A93-7A93.fasta_DM_10_1_5/domains-7A93-A-k2.spec --load-chains A  -f 7A93.pdb --domain-labels results_7A93-7A93.fasta_DM_10_1_5/domains-7A93-C-k2.spec --load-chains C


* lRMSD for the id alignment using 1074 residues: 10.10
* Spectrus mode MSA: valid length and alignment length are  1074 1287 residues

* kpax
Statistics:
Alignment length: 882
Alignment score : 673.970199
Alignment identity percentage: 0.927438
Alignment similarity percentage: 0.933107
Alignment lRMSD : 1.696043
Alignment dRMSD : 1.278701


* combined-rmsd with k=2
Label comparison between chain A of  and chain C of  -- one line: label lRMSD #amino acids
Dom-0 9.401	627
Dom-1 0.870	388
Weighted lRMSD 7.409 involving a total of 1015 amino acids

* combined-rmsd with k=3
Label comparison between chain A of  and chain C of  -- one line: label lRMSD #amino acids
Dom-0 1.700	358
Dom-1 7.702	269
Dom-2 0.870	388
Weighted lRMSD 4.127 involving a total of 1015 amino acids


## 7A93.pdb 6XRA.pdb : fusion machinery : too many refolding events => of no interest

# i################################################################################
# AcrB
# i################################################################################

sbl-pdb-align.py -f 4zit.pdb --chains A B C
mv unaligned.fasta 4zit_ABC.fasta   # Identical chains -> No alignemnt to make
mv unaligned.txt 4zit_ABC.txt
./sbl-spectrus-run.py --msa-fpath 4zit_ABC.fasta --structures-fpath 4zit_ABC.txt

# i################################################################################
# DB of molecular motions
# i################################################################################

# 1ggg 1wdn
# ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
NB: 1wdn.pdb patched to assign GLN 227 to a new chain B
ATOMS chainid also changed

HET    GLN  B 227       9

(DM)
sbl-spectrus-run.py --pdb-fpath 1ggg.pdb --load-chains A --output-dir 1ggg-dm
sbl-spectrus-run.py --pdb-fpath 1wdn.pdb --load-chains A --output-dir 1wdn-dm

(MSA)
sbl-pdb-align.py -f 1ggg.pdb 1wdn.pdb --chains A A
sbl-spectrus-run.py --msa-fpath 1ggg-1wdn.fasta --structures-fpath 1ggg-1wdn.txt  --output-dir 1ggg-1wdn

sbl-kpax-iterative-alignment.exe -f 1ggg.pdb -f 1wdn.pdb --load-chains A --load-chains A -v 2
sbl-rmsd-flexible-proteins-kpax.exe  -f 1ggg.pdb --domain-labels 1ggg-1wdn/domains-1ggg-A-k2.spec --load-chains A -f 1wdn.pdb --domain-labels 1ggg-1wdn/domains-1wdn-A-k2.spec --load-chains A


// --allow-incomplete-chains -p 3
// -d results-new/two-pc

* lRMSD for the id alignment using 220 residues: 5.34
* Spectrus mode MSA: valid length and alignment length are  220 226 residues
* ccl: OK

* kpax:
Alignment length: 164
Alignment score : 74.435674
Alignment identity percentage: 0.378049
Alignment similarity percentage: 0.445122
Alignment lRMSD : 3.275461

* combined-rmsd:
Label comparison between chain A of  and chain A of  -- one line: label lRMSD #amino acids
Dom-0 0.867	119
Dom-1 1.912	96
Weighted lRMSD 1.431 involving a total of 215 amino acids




# 1n0u 1n0v
# ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#

10u: Elongation factor 2 (EF2) in complex with sordarin

queyras23-fcazals> sbl-pdb-parse.py  -f 1n0u.pdb 
1n0u.pdb
model idx:0 chain_id:A aa_in_primary_seq:842 aa_in_struct:819 resid_min:3 resid_max:842 resid_span:840


queyras23-fcazals> sbl-pdb-parse.py -f 1n0v.pdb
1n0v.pdb
model idx:0 chain_id:C aa_in_primary_seq:842 aa_in_struct:825 resid_min:2 resid_max:842 resid_span:841
model idx:0 chain_id:D aa_in_primary_seq:842 aa_in_struct:825 resid_min:2 resid_max:842 resid_span:841


sbl-spectrus-run.py --pdb-fpath 1n0u.pdb --load-chains A --output-dir 1n0u-dm
sbl-spectrus-run.py --pdb-fpath 1n0v.pdb --load-chains C --output-dir 1n0v-dm

(MSA)
sbl-pdb-align.py -f 1n0u.pdb  1n0v.pdb --chains A C
sbl-spectrus-run.py --msa-fpath 1n0u-1n0v.fasta --structures-fpath 1n0u-1n0v.txt --output-dir 1n0u-1n0v-msa

sbl-kpax-iterative-alignment.exe -f  1n0u.pdb  -f 1n0v.pdb --load-chains A --load-chains C -v 2
sbl-rmsd-flexible-proteins-kpax.exe  -f 1n0u.pdb --domain-labels results_1n0u-1n0v.fasta_DM_10_1_5/domains-1n0u-A-k2.spec --load-chains A -f 1n0v.pdb --domain-labels results_1n0u-1n0v.fasta_DM_10_1_5/domains-1n0v-C-k2.spec --load-chains C

* lRMSD for the id alignment using 818 residues: 13.60
* Spectrus mode MSA: valid length and alignment length are  819 842 residues
* ccl: OK

* kpax:
Alignment length: 537
Alignment score : 412.277153
Alignment identity percentage: 0.851024
Alignment similarity percentage: 0.869646
Alignment lRMSD : 4.173821
Alignment dRMSD : 2.799473

* combined-rmsd:
Label comparison between chain A of  and chain C of  -- one line: label lRMSD #amino acids
Dom-0 1.244	459
Dom-1 2.106	325
Weighted lRMSD 1.657 involving a total of 784 amino acids


## 1n0u.pdb
model idx:0 chain_id:A aa_in_seq:842 aa_in_struct:819 resid_min:3 resid_max:842 resid_span:840
## 1n0v.pdb
model idx:0 chain_id:C aa_in_seq:842 aa_in_struct:825 resid_min:2 resid_max:842 resid_span:841
model idx:0 chain_id:D aa_in_seq:842 aa_in_struct:825 resid_min:2 resid_max:842 resid_span:841


# 1eps 1g6s
# ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
ATT: 1eps only has CA atoms => cannot run Kpax

sbl-pdb-align.py -f 1eps.pdb 1g6s.pdb --chains A A
sbl-spectrus-run.py --msa-fpath 1eps-1g6s.fasta --structures-fpath 1eps-1g6s.txt --output-dir 1eps-1g6s

sbl-kpax-iterative-alignment.exe -f 1eps.pdb -f 1g6s.pdb  --load-chains A --load-chains A -v 2 (BUG)
sbl-rmsd-flexible-proteins-kpax.exe  -f 1eps.pdb --domain-labels results_1eps-1g6s.fasta_DM_10_1_5/domains-1eps-A-k2.spec --load-chains A -f 1g6s.pdb --domain-labels results_1eps-1g6s.fasta_DM_10_1_5/domains-1g6s-A-k2.spec --load-chains A

* lRMSD for the id alignment using 426 residues: 7.59
* Spectrus mode MSA: valid length and alignment length are  425 429 residues
* ccl: OK


## 1eps.pdb
model idx:0 chain_id:A aa_in_seq:427 aa_in_struct:427 resid_min:1 resid_max:427 resid_span:427
## 1g6s.pdb
model idx:0 chain_id:A aa_in_seq:427 aa_in_struct:427 resid_min:1 resid_max:427 resid_span:427



## Acrb ???

## Class II fusion or covid spike ???



# i################################################################################
# KO cases
# i################################################################################


# 1k20 1k23 KO: too many - in MSA ... despite the length of the alignment
# ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#

sbl-pdb-align.py -f 1k20.pdb 1k23.pdb --chains A A
./sbl-spectrus-run.py --msa-fpath 1k20-1k23.fasta --structures-fpath 1k20-1k23.txt

* lRMSD = 11.65
* Spectrus mode MSA: valid length and alignment length are  190 427 residues !!!!!!!!!!!
* ccl: too few aligned+valid residues

## 1k20.pdb
model idx:0 chain_id:A aa_in_seq:310 aa_in_struct:310 resid_min:2 resid_max:311 resid_span:310
model idx:0 chain_id:B aa_in_seq:310 aa_in_struct:310 resid_min:2 resid_max:311 resid_span:310
## 1k23.pdb
model idx:0 chain_id:A aa_in_seq:309 aa_in_struct:307 resid_min:1 resid_max:307 resid_span:307
model idx:0 chain_id:B aa_in_seq:309 aa_in_struct:307 resid_min:1 resid_max:307 resid_span:307
model idx:0 chain_id:C aa_in_seq:309 aa_in_struct:308 resid_min:1 resid_max:308 resid_span:308
model idx:0 chain_id:D aa_in_seq:309 aa_in_struct:231 resid_min:1 resid_max:307 resid_span:307


# 1k93 1k8t
# ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#

sbl-pdb-align.py -f 1k93.pdb 1k8t.pdb --chains A A
./sbl-spectrus-run.py --msa-fpath ./1k93-1k8t.fasta --structures-fpath ./1k93-1k8t.txt

* lRMSD = 1.28
* Spectrus mode MSA: valid length and alignment length are  474 510 residues
* ccl: structural differences hardly visible

## 1k93.pdb
model idx:0 chain_id:A aa_in_seq:510 aa_in_struct:485 resid_min:292 resid_max:798 resid_span:507
model idx:0 chain_id:B aa_in_seq:510 aa_in_struct:467 resid_min:294 resid_max:798 resid_span:505
model idx:0 chain_id:C aa_in_seq:510 aa_in_struct:503 resid_min:292 resid_max:798 resid_span:507
model idx:0 chain_id:D aa_in_seq:144 aa_in_struct:143 resid_min:5 resid_max:147 resid_span:143
model idx:0 chain_id:E aa_in_seq:144 aa_in_struct:143 resid_min:5 resid_max:147 resid_span:143
model idx:0 chain_id:F aa_in_seq:144 aa_in_struct:143 resid_min:5 resid_max:147 resid_span:143
## 1k8t.pdb
model idx:0 chain_id:A aa_in_seq:510 aa_in_struct:498 resid_min:291 resid_max:799 resid_span:509

# 1cu1 8ohm
# ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
sbl-pdb-align.py -f   1cu1.pdb 8ohm.pdb --chains A A
./sbl-spectrus-run.py --msa-fpath 1cu1-8ohm.fasta --structures-fpath 1cu1-8ohm.txt

* lRMSD = 4.39
* Spectrus mode MSA: valid length and alignment length are  411 661 residues
* ccl: too much fragmentation

## 8ohm.pdb
model idx:0 chain_id:A aa_in_seq:435 aa_in_struct:435 resid_min:190 resid_max:624 resid_span:435
## 1cu1.pdb
model idx:0 chain_id:A aa_in_seq:645 aa_in_struct:645 resid_min:3 resid_max:720 resid_span:718
model idx:0 chain_id:B aa_in_seq:645 aa_in_struct:645 resid_min:1003 resid_max:1720 resid_span:718


# i################################################################################
# i################################################################################




# 1bp5 1tfd
# ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
sbl-pdb-align.py -f 1bp5.pdb 1tfd.pdb  --chains A A
./sbl-spectrus-run.py --msa-fpath 1bp5-1tfd.fasta --structures-fpath 1bp5-1tfd.txt


* lRMSD = 6.64
* Spectrus mode MSA: valid length and alignment length are  246 388 residues
* ccl: use kpax ... confo changes within domains

## 1tfd.pdb
model idx:0 chain_id:A aa_in_seq:304 aa_in_struct:294 resid_min:6 resid_max:304 resid_span:299
## 1bp5.pdb
model idx:0 chain_id:A aa_in_seq:337 aa_in_struct:328 resid_min:4 resid_max:331 resid_span:328
model idx:0 chain_id:B aa_in_seq:337 aa_in_struct:328 resid_min:4 resid_max:331 resid_span:328
model idx:0 chain_id:C aa_in_seq:337 aa_in_struct:334 resid_min:4 resid_max:337 resid_span:334
model idx:0 chain_id:D aa_in_seq:337 aa_in_struct:334 resid_min:4 resid_max:337 resid_span:334



#i################################################################################

* lRMSD for the id alignment using 372 residues: 25.47
* Spectrus mode MSA: valid length and alignment length are  141 645 residues
* ccl: try the alignment from "Structural Basis of Eukaryotic Cell-Cell Fusion" Cell 2014


queyras23-fcazals> sbl-pdb-parse.py  -f 1RER.pdb 1URZ.pdb

1RER.pdb
model idx:0 chain_id:A aa_in_primary_seq:391 aa_in_struct:391 resid_min:1 resid_max:391 resid_span:391
model idx:0 chain_id:B aa_in_primary_seq:391 aa_in_struct:391 resid_min:1 resid_max:391 resid_span:391
model idx:0 chain_id:C aa_in_primary_seq:391 aa_in_struct:391 resid_min:1 resid_max:391 resid_span:391

1URZ.pdb
model idx:0 chain_id:A aa_in_primary_seq:401 aa_in_struct:382 resid_min:2 resid_max:401 resid_span:400
model idx:0 chain_id:B aa_in_primary_seq:401 aa_in_struct:387 resid_min:2 resid_max:401 resid_span:400
model idx:0 chain_id:C aa_in_primary_seq:401 aa_in_struct:385 resid_min:2 resid_max:401 resid_span:400
model idx:0 chain_id:D aa_in_primary_seq:401 aa_in_struct:386 resid_min:2 resid_max:401 resid_span:400
model idx:0 chain_id:E aa_in_primary_seq:401 aa_in_struct:382 resid_min:2 resid_max:401 resid_span:400
model idx:0 chain_id:F aa_in_primary_seq:401 aa_in_struct:388 resid_min:2 resid_max:401 resid_span:400


# i ##############################################################################
# Commands for the notebook
# i ##############################################################################

## sbl-spectrus-run.py --pdb-fpath data/DB-molecular-motions/1ggg.pdb --load-chains A --output-dir 1ggg-1wdn
sbl-spectrus-run.py --pdb-fpath data/DB-molecular-motions/1wdn.pdb --load-chains A --output-dir 1ggg-1wdn

# todo: fix
sbl-pdb-align.py -f data/DB-molecular-motions/1ggg.pdb data/DB-molecular-motions/1wdn.pdb --chains A A


# todo: if --output-dir passed: all outputs into that dir
sbl-pdb-align.py -f data/DB-molecular-motions/1ggg.pdb data/DB-molecular-motions/1wdn.pdb --chains A A --output-dir 1ggg-1wdn


# todo: copy the ori pdf files too???
sbl-spectrus-run.py --msa-fpath 1ggg-1wdn/1ggg-1wdn.fasta --structures-fpath 1ggg-1wdn/1ggg-1wdn.txt  --output-dir 1ggg-1wdn


sbl-kpax-iterative-alignment.exe -f data/DB-molecular-motions/1ggg.pdb -f data/DB-molecular-motions/1wdn.pdb --load-chains A --load-chains A -v 2

sbl-rmsd-flexible-proteins-kpax.exe  -f 1ggg.pdb --domain-labels 1ggg-1wdn/domains-1ggg-A-k2.spec --load-chains A -f 1wdn.pdb --domain-labels 1ggg-1wdn/domains-1wdn-A-k2.spec --load-chains A
