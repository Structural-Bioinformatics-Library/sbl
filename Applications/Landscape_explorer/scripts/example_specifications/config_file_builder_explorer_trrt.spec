#The executable.
EXECUTABLE $SBL_DIR/Applications/Landscape_explorer/scripts/config_file_builder.py

#There is no Input File Option.
IFO-ASSOC-RULE none

NFO model "bln69"
NFO number 50000
NFO delta 0.1
NFO Boltzmann 1
NFO temp-init 1
NFO fails-temp 10
NFO lambda-temp 1.05
NFO tau-delta 0.95
NFO fails-delta 5
NFO points-file "$MOLS_ARCHIVES_REF/landscapes/bln/oakley_wales_data/pathsample-mins-ordered-10-lowest.pointd"
NFO num-point 1 4 5 6
NFO e "a"

