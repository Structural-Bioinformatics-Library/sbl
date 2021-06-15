#The executable.
EXECUTABLE sbl-cluster-MTB-euclid.exe

#There is a unique IFO, with one execution per value i.e. file.
IFO-ASSOC-RULE unary
IFO points-file "\.txt$"

NFO num-neighbors 4
NFO persistence-threshold 0.1

# output files with proper prefix
NFO o
