#The executable.
EXECUTABLE $SBL_DIR/Applications/Landscape_explorer/src/Landscape_explorer/stratified-trrt-BLN.exe

IFO-ASSOC-RULE common-regex "_\d.txt"

IFO f ".*lower"
IFO f ".*upper"

NFO e a
NFO l
NFO v
