export PATH=${PATH}:${SBL_DIR_INSTALL}/Applications/Spectrus/src/Spectrus:${SBL_DIR_INSTALL}/Core/D_family_matching/src/D_family_matching/
cp ${SBL_DIR}/Applications/Spectrus/demos/Spectrus/data/chainsaw/1a8e.pdb .
python3 ${SBL_DIR}/Applications/Spectrus/scripts/sbl-spectrus-run.py --mode DM --pdb-fpath 1a8e.pdb --load-chains A
