# the executable
EXECUTABLE sbl-vorlume-pdb.exe

# there is no Input File Option
IFO-ASSOC-RULE unary

# any .pdb file from the dataset is elibigle for the option -f, as specified by the python regex
# NB: the dataset name is specified when constructing the batch in the python script
IFO f "\.pdb$"

# these are the Non File Options for the executable
NFO log
NFO output-prefix
NFO verbose
NFO water
NFO radius 0 1.4
