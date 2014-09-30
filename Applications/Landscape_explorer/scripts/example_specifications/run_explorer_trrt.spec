#The executable.
EXECUTABLE $SBL_DIR/Applications/Landscape_explorer/src/trrt-BLN.exe

#There is no Input File Option.
IFO-ASSOC-RULE unary

IFO f ".*txt"

NFO e a
NFO criterion-number 2
NFO test-number 2
NFO c ../checkpoint_gm.txt
