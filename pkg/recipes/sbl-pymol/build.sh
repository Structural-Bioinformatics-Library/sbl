# this post-link script goes against conda recommandations because if copies files outside of the conda environment

mkdir -p ${PREFIX}/plugins/
mkdir -p ${PREFIX}/plugins/pymol/

cp ${SRC_DIR}/Applications/Multiple_interface_string_alignment/plugins/pymol/Multiple_interface_string_alignment-pymol.py ${PREFIX}/plugins/pymol/
cp ${SRC_DIR}/Applications/Space_filling_model_interface/plugins/pymol/Space_filling_model_interface-pymol.py  ${PREFIX}/plugins/pymol/
cp ${SRC_DIR}/Applications/Space_filling_model_surface_volume/plugins/pymol/Space_filling_model_surface_volume-pymol.py  ${PREFIX}/plugins/pymol/
cp ${SRC_DIR}/Applications/Space_filling_model_interface/plugins/pymol/Space_filling_model_interface-pymol.py  ${PREFIX}/plugins/pymol/
cp ${SRC_DIR}/Applications/Space_filling_model_interface_finder/plugins/pymol/Space_filling_model_interface_finder_chains-pymol.py  ${PREFIX}/plugins/pymol/
cp ${SRC_DIR}/Applications/Space_filling_model_interface_finder/plugins/pymol/Space_filling_model_interface_finder_domains-pymol.py  ${PREFIX}/plugins/pymol/
