#The executable.
EXECUTABLE $SBL_DIR/Applications/Landscape_explorer/scripts/config_file_builder.py

#There is no Input File Option.
IFO-ASSOC-RULE none

NFO model "bln69"
NFO number 50000
NFO delta 0.7
NFO Boltzmann 1
NFO temp-init 1
NFO fails-temp 10
NFO lambda-temp 0.90
NFO fails-delta 10
NFO points-file "$SBL_DIR/Applications/Landscape_explorer/scripts/pathsample-mins-ordered-10-lowest.pointd"
NFO num-point 1 4 5 6
NFO suffix "upper"
NFO e "a"
