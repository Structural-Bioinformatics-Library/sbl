#The executable.
EXECUTABLE $SBL_DIR/Applications/Landscape_explorer/scripts/config_file_builder.py

#There is no Input File Option.
IFO-ASSOC-RULE none

NFO model "bln69"
NFO number 50000
NFO delta 0.05
NFO Boltzmann 1
NFO temp-init 1
NFO fails-temp 10
NFO lambda-temp 0.1
NFO tau-delta 0.95
NFO fails-delta 5
NFO points-file "$SBL_DIR/Applications/Landscape_explorer/scripts/near_minima_extend_a_delta_0_4.txt"
NFO num-point 1 5 8
NFO e "g"

