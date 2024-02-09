export PATH=${PATH}:${SBL_DIR_INSTALL}/Applications/Spectrus/src/Spectrus:${SBL_DIR_INSTALL}/Core/D_family_matching/src/D_family_matching/
cp ${SBL_DIR}/Applications/Spectrus/data/datasets/spectrus_orig/1ake.pdb .
cp ${SBL_DIR}/Applications/Spectrus/data/datasets/spectrus_orig/4ake.pdb .
python3 ${SBL_DIR}/scripts/sbl-pdb-align.py -f 1ake.pdb 4ake.pdb --chains A A
python3 ${SBL_DIR}/Applications/Spectrus/scripts/sbl-spectrus-run.py --msa-fpath 1ake-4ake.fasta --structures-fpath 1ake-4ake.txt
python3 ${SBL_DIR}/Applications/Spectrus/scripts/sbl-spectrus-run.py --mode DM --pdb-fpath 1ake.pdb --load-chains A --stiffness-cov 10 --sse
python3 ${SBL_DIR}/Applications/Spectrus/scripts/sbl-spectrus-run.py --mode DM --pdb-fpath 4ake.pdb --load-chains A --stiffness-cov 10 --sse
rm 4ake.pdb 1ake.pdb
