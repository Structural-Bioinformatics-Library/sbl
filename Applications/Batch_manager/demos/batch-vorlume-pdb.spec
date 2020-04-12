#The executable.
EXECUTABLE sbl-vorlume-pdb.exe

#Any .pdb file from the dataset is elibigle for the option -f, as specified by the python regex.
#NB: the dataset name is specified when constructing the batch in the python script.
IFO f "\.pdb$"

#There is a unique IFO, with one execution per value i.e. file.
IFO-ASSOC-RULE unary

#These are the Non File Options for the executable.
NFO log
NFO output-prefix
NFO verbose
NFO no-water
NFO radius 0 1.4
NFO p 4
