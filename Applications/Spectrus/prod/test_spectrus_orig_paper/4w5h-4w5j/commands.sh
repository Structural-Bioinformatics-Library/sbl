export PATH=${PATH}:${SBL_DIR_INSTALL}/Applications/Spectrus/src/Spectrus:${SBL_DIR_INSTALL}/Core/D_family_matching/src/D_family_matching/
cp ${SBL_DIR}/Applications/Spectrus/data/datasets/spectrus_orig/4w5h.pdb .
cp ${SBL_DIR}/Applications/Spectrus/data/datasets/spectrus_orig/4w5j.pdb .
python3 ${SBL_DIR}/scripts/sbl-pdb-align.py -f 4w5h.pdb 4w5j.pdb --chains A A
python3 ${SBL_DIR}/Applications/Spectrus/scripts/sbl-spectrus-run.py --msa-fpath 4w5h-4w5j.fasta --structures-fpath 4w5h-4w5j.txt
python3 ${SBL_DIR}/Applications/Spectrus/scripts/sbl-spectrus-run.py --mode DM --pdb-fpath 4w5h.pdb --load-chains A
python3 ${SBL_DIR}/Applications/Spectrus/scripts/sbl-spectrus-run.py --mode DM --pdb-fpath 4w5j.pdb --load-chains A
#rm 4w5h.pdb 4w5j.pdb
