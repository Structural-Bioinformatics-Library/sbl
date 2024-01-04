export PATH=${PATH}:${SBL_DIR_INSTALL}/Applications/Spectrus/src/Spectrus:${SBL_DIR_INSTALL}/Core/D_family_matching/src/D_family_matching/
cp ${SBL_DIR}/Applications/Spectrus/data/datasets/spectrus_orig/4ntz.pdb .
cp ${SBL_DIR}/Applications/Spectrus/data/datasets/spectrus_orig/4nu0.pdb .
python3 ${SBL_DIR}/scripts/sbl-pdb-align.py -f 4ntz.pdb 4nu0.pdb --chains A A
python3 ${SBL_DIR}/Applications/Spectrus/scripts/sbl-spectrus-run.py --msa-fpath 4ntz-4nu0.fasta --structures-fpath 4ntz-4nu0.txt
python3 ${SBL_DIR}/Applications/Spectrus/scripts/sbl-spectrus-run.py --mode DM --pdb-fpath 4ntz.pdb --load-chains A
python3 ${SBL_DIR}/Applications/Spectrus/scripts/sbl-spectrus-run.py --mode DM --pdb-fpath 4nu0.pdb --load-chains A
rm 4ntz.pdb 4nu0.pdb
