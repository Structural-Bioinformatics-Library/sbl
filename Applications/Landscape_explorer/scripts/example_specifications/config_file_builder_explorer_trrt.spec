#The executable.
EXECUTABLE $SBL_DIR/Applications/Landscape_explorer/scripts/config_file_builder.py

#There is no Input File Option.
IFO-ASSOC-RULE none

NFO model "bln69"
NFO number 100000
NFO delta 0.6 0.5 0.4
NFO Boltzmann 1
NFO temp-init 3.4
NFO fails-temp 10
NFO lambda-temp 0.01
NFO points-file "$SBL_DIR/Applications/Landscape_explorer/scripts/near_minima_extend_a.txt"
NFO num-point 0

