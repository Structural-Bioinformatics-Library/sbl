#The executable.
EXECUTABLE $SBL_DIR/Applications/Landscape_explorer/src/Landscape_explorer/trrt-BLN.exe

#There is no Input File Option.
IFO-ASSOC-RULE unary

IFO f ".*txt"

NFO e a
NFO criterion 1
NFO test 2
NFO multi ../checkpoint_gm.txt
NFO v
NFO l
