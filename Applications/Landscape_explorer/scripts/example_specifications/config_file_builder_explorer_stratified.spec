#The executable.
EXECUTABLE $SBL_DIR/Applications/Landscape_explorer/scripts/config_file_builder.py

#There is no Input File Option.
IFO-ASSOC-RULE none

NFO model "bln69"
NFO number 10000
NFO Boltzmann 1
NFO temp-init 1
NFO points-file "$SBL_DIR/Applications/Landscape_explorer/scripts/pathsample-mins-ordered-10-lowest.pointd"
NFO e "a"
NFO tau-delta 0.95
NFO fails-delta 10
NFO fails-temp 10



#NFO (suffix, delta, lambda-temp, num-point, points-file) ("lower_2", 0.2, 0.95, 4,"$SBL_DIR/Applications/Landscape_explorer/scripts/pathsample-mins-ordered-10-lowest.pointd") ("lower_3", 0.2, 0.95, 5,"$SBL_DIR/Applications/Landscape_explorer/scripts/pathsample-mins-ordered-10-lowest.pointd") ("lower_4", 0.2, 0.95, 6,"$SBL_DIR/Applications/Landscape_explorer/scripts/pathsample-mins-ordered-10-lowest.pointd") ("upper_2", 0.7, 0.90, 4,"$SBL_DIR/Applications/Landscape_explorer/scripts/near-mins-ordered-10-lowest.pointd")  ("upper_3", 0.7, 0.90, 5,"$SBL_DIR/Applications/Landscape_explorer/scripts/near-mins-ordered-10-lowest.pointd")  ("upper_4", 0.7, 0.90, 6,"$SBL_DIR/Applications/Landscape_explorer/scripts/near-mins-ordered-10-lowest.pointd")

NFO (suffix, delta, lambda-temp, num-point, points-file) ("lower_1", 0.1, 0.95, 1,"$SBL_DIR/Applications/Landscape_explorer/scripts/pathsample-mins-ordered-10-lowest.pointd")   ("lower_2", 0.1, 0.95, 4,"$SBL_DIR/Applications/Landscape_explorer/scripts/pathsample-mins-ordered-10-lowest.pointd") ("lower_3", 0.1, 0.95, 5,"$SBL_DIR/Applications/Landscape_explorer/scripts/pathsample-mins-ordered-10-lowest.pointd") ("lower_4", 0.1, 0.95, 6,"$SBL_DIR/Applications/Landscape_explorer/scripts/pathsample-mins-ordered-10-lowest.pointd") ("upper_1", 0.5, 0.90, 1,"$SBL_DIR/Applications/Landscape_explorer/scripts/near-mins-ordered-10-lowest.pointd") ("upper_2", 0.5, 0.90, 4,"$SBL_DIR/Applications/Landscape_explorer/scripts/near-mins-ordered-10-lowest.pointd")  ("upper_3", 0.5, 0.90, 5,"$SBL_DIR/Applications/Landscape_explorer/scripts/near-mins-ordered-10-lowest.pointd")  ("upper_4", 0.5, 0.90, 6,"$SBL_DIR/Applications/Landscape_explorer/scripts/near-mins-ordered-10-lowest.pointd") 

