#The executable.
EXECUTABLE $SBL_DIR/Applications/Landscape_explorer/src/Landscape_explorer/hybrid-TRRT-BH-BLN.exe

#There is no Input File Option.
IFO-ASSOC-RULE unary

IFO f ".*txt"

NFO e a
NFO criterion-number 2
NFO test-number 3
NFO multi-check-point ../checkpoint_gm.txt
NFO l
NFO v
