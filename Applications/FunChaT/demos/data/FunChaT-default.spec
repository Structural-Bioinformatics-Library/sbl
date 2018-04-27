#The executable. FunChaT assumes the user has linked it to his path
EXECUTABLE sbl-structural-motifs-rigid.exe

#There is a unique IFO, with one execution per value i.e. file.
IFO-ASSOC-RULE combinatorial 2

#Any .pdb file from the dataset is elibigle for the option -f, as specified by the python regex.
#NB: the dataset name is specified when constructing the batch in the python script.
IFO f "\.pdb"

#These are the Default Non File Options for the executable.
# The user should custom fit them to his dataset. 
NFO load-chains A
NFO load-chains A
NFO p 3
NFO v
NFO l
NFO no-water
NFO no-popup
