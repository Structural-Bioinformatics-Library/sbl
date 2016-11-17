#The executable.
EXECUTABLE sbl-Morse-theory-based-analyzer-nng-euclid-density-gauss.exe

#There is a unique IFO, with one execution per value i.e. file.
IFO-ASSOC-RULE unary
IFO points-file "\.txt$"

NFO num-neighbors 10
NFO persistence-threshold 1
NFO split-basins 
NFO report-MSW-as-txt
NFO no-popup

# output files with proper prefix
NFO o
