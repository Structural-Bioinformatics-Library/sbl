#The executable.
EXECUTABLE $SBL_DIR/Applications/Landscape_explorer/src/Landscape_explorer/basin-hopping-BLN.exe

#There is no Input File Option.
IFO-ASSOC-RULE unary

IFO f ".*txt"

NFO e a
#NFO criterion-number 2
NFO multi ../checkpoint_gm.txt
NFO l
NFO v
