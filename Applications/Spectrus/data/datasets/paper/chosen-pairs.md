sbl-pdb-align.py -f 1eps.pdb 1g6s.pdb --chains A A
./sbl-spectrus-run.py --msa-fpath --structures-fpath


# 1ggg 1wdn OK
# ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#

sbl-pdb-align.py -f 1ggg.pdb 1wdn.pdb --chains A A
./sbl-spectrus-run.py --msa-fpath 1ggg-1wdn.fasta --structures-fpath 1ggg-1wdn.txt



# 1k20 1k23 KO: too many - in MSA ... despite the length of the alignment
# ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#

sbl-pdb-align.py -f 1k20.pdb 1k23.pdb --chains A A
./sbl-spectrus-run.py --msa-fpath 1k20-1k23.fasta --structures-fpath 1k20-1k23.txt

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

BUG since 485 and 498 aa
sbl-spectrus.exe --msa-fpath ./1k93-1k8t.fasta --structures-fpath ./1k93-1k8t.txt
Mode MSA: valid alignment length is 219 residues

## 1k93.pdb
model idx:0 chain_id:A aa_in_seq:510 aa_in_struct:485 resid_min:292 resid_max:798 resid_span:507
model idx:0 chain_id:B aa_in_seq:510 aa_in_struct:467 resid_min:294 resid_max:798 resid_span:505
model idx:0 chain_id:C aa_in_seq:510 aa_in_struct:503 resid_min:292 resid_max:798 resid_span:507
model idx:0 chain_id:D aa_in_seq:144 aa_in_struct:143 resid_min:5 resid_max:147 resid_span:143
model idx:0 chain_id:E aa_in_seq:144 aa_in_struct:143 resid_min:5 resid_max:147 resid_span:143
model idx:0 chain_id:F aa_in_seq:144 aa_in_struct:143 resid_min:5 resid_max:147 resid_span:143
## 1k8t.pdb
model idx:0 chain_id:A aa_in_seq:510 aa_in_struct:498 resid_min:291 resid_max:799 resid_span:509

# 1n0u 1n0v
# ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#


## 1n0u.pdb
model idx:0 chain_id:A aa_in_seq:842 aa_in_struct:819 resid_min:3 resid_max:842 resid_span:840
## 1n0v.pdb
model idx:0 chain_id:C aa_in_seq:842 aa_in_struct:825 resid_min:2 resid_max:842 resid_span:841
model idx:0 chain_id:D aa_in_seq:842 aa_in_struct:825 resid_min:2 resid_max:842 resid_span:841


# 1tfd 1bp5
# ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#

## 1tfd.pdb
model idx:0 chain_id:A aa_in_seq:304 aa_in_struct:294 resid_min:6 resid_max:304 resid_span:299
## 1bp5.pdb
model idx:0 chain_id:A aa_in_seq:337 aa_in_struct:328 resid_min:4 resid_max:331 resid_span:328
model idx:0 chain_id:B aa_in_seq:337 aa_in_struct:328 resid_min:4 resid_max:331 resid_span:328
model idx:0 chain_id:C aa_in_seq:337 aa_in_struct:334 resid_min:4 resid_max:337 resid_span:334
model idx:0 chain_id:D aa_in_seq:337 aa_in_struct:334 resid_min:4 resid_max:337 resid_span:334

# 8ohm 1cu1
# ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#

## 8ohm.pdb
model idx:0 chain_id:A aa_in_seq:435 aa_in_struct:435 resid_min:190 resid_max:624 resid_span:435
## 1cu1.pdb
model idx:0 chain_id:A aa_in_seq:645 aa_in_struct:645 resid_min:3 resid_max:720 resid_span:718
model idx:0 chain_id:B aa_in_seq:645 aa_in_struct:645 resid_min:1003 resid_max:1720 resid_span:718


#i################################################################################


## 1ggg.pdb KO for chains A and A: too many
# ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#

model idx:0 chain_id:A aa_in_seq:226 aa_in_struct:220 resid_min:5 resid_max:224 resid_span:220
model idx:0 chain_id:B aa_in_seq:226 aa_in_struct:220 resid_min:5 resid_max:224 resid_span:220
## 1wdn.pdb
model idx:0 chain_id:A aa_in_seq:226 aa_in_struct:224 resid_min:4 resid_max:227 resid_span:224



# 1eps 1g6s KO: pb in 1eps.pdb
# ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#

sbl-pdb-align.py -f 1eps.pdb 1g6s.pdb --chains A A
./sbl-spectrus-run.py --msa-fpath 1eps-1g6s.fasta --structures-fpath 1eps-1g6s.txt

## 1eps.pdb
model idx:0 chain_id:A aa_in_seq:427 aa_in_struct:427 resid_min:1 resid_max:427 resid_span:427
## 1g6s.pdb
model idx:0 chain_id:A aa_in_seq:427 aa_in_struct:427 resid_min:1 resid_max:427 resid_span:427

