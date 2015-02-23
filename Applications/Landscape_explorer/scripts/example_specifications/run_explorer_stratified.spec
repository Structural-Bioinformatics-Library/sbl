#The executable.
EXECUTABLE $SBL_DIR/Applications/Landscape_explorer/src/Landscape_explorer/stratified-trrt-BLN.exe

IFO-ASSOC-RULE cartesian-product

IFO f ".*lower.txt"
IFO f ".*upper.txt"

NFO e a
NFO l
NFO v
