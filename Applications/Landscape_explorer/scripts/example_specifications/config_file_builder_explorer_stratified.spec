#The executable.
EXECUTABLE $SBL_DIR/Applications/Landscape_explorer/scripts/config_file_builder.py

#There is no Input File Option.
IFO-ASSOC-RULE none

NFO model "bln69"
NFO number 50000
NFO Boltzmann 1
NFO temp-init 1
NFO points-file "$SBL_DIR/Applications/Landscape_explorer/scripts/pathsample-mins-ordered-10-lowest.pointd"
NFO e "a"
NFO tau-delta 0.95
NFO fails-delta 10
NFO fails-temp 10

NFO (suffix, delta, lambda-temp, num-point) ("lower", 0.2, 0.95, 1) ("upper", 0.7, 0.90, 1) ("upper", 0.7, 0.90, 4)  ("upper", 0.7, 0.90, 5)  ("upper", 0.7, 0.90, 6) 

