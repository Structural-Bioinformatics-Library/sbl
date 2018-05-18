#The executable. The user can choose any of the executables provided in Structural_motifs
EXECUTABLE sbl-structural-motifs-chains-kpax.exe

#There is a unique IFO, with one execution per value i.e. file.
IFO-ASSOC-RULE combinatorial 2

#Any .pdb file from the dataset is elibigle for the option -f, as specified by the python regex.
#NB: the dataset name is specified when constructing the batch in the python script.
IFO pdb-file "\.pdb"

#These are the Default Non File Options for the executable.
# The user should custom fit them to his dataset. 
NFO chains A
NFO chains A
NFO p 3
NFO v
NFO l
NFO allow-incomplete-chains
NFO no-popup
