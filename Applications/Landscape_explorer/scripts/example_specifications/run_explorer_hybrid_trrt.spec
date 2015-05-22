#The executable.
EXECUTABLE $SBL_DIR/Applications/Landscape_explorer/src/Landscape_explorer/hybrid-TRRT-BH-BLN.exe

#There is no Input File Option.
IFO-ASSOC-RULE unary

IFO f ".*txt"

NFO e a
NFO criterion 1
NFO test 3
NFO switch 1000
#NFO multi ../checkpoint_gm.txt
NFO l
NFO v
