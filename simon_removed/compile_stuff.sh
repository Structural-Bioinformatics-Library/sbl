#! /usr/bin/zsh

cd Applications/Space_filling_model_interface/build_release
cmake-clean.py
cmake ../src/Space_filling_model_interface/
make -j 2
mv *.exe $SBL_BIN_DIR
cd $SBL_DIR

cd Applications/Space_filling_model_interface_finder/build_release
cmake-clean.py
cmake ../src/Space_filling_model_interface_finder/
make -j 2
mv *.exe $SBL_BIN_DIR
cd $SBL_DIR

cd Applications/Space_filling_model_shelling_diagram_surface_encoding/build_release
cmake-clean.py
cmake ../src/Space_filling_model_shelling_diagram_surface_encoding/
make -j 2
mv *.exe $SBL_BIN_DIR
cd $SBL_DIR

cd Applications/Space_filling_model_surface_volume/build_release
cmake-clean.py
cmake ../src/Space_filling_model_surface_volume/
make -j 2
mv *.exe $SBL_BIN_DIR
cd $SBL_DIR


cd Core/Alignment_engines/src/Alignment_engines/build
cmake-clean.py
cmake ..
make -j 2
mv *.exe $SBL_BIN_DIR
cd $SBL_DIR

cd Core/Morse_theory_based_analyzer/build_release
cmake-clean.py
cmake ../src/Morse_theory_based_analyzer
make -j 2
mv *.exe $SBL_BIN_DIR
cd $SBL_DIR


# cd Applications/Immuno/src/protein_sequence_alignment/build
# cmake-clean.py
# cmake ..
# make -j 2
# mv *.exe $SBL_BIN_DIR
# cd $SBL_DIR

# cd Applications/Immuno/src/protein_sequence_alignment_for_module/build
# cmake-clean.py
# cmake ..
# make -j 2
# mv *.exe $SBL_BIN_DIR
# cd $SBL_DIR


