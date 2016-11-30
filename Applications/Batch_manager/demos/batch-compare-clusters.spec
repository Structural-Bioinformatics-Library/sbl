EXECUTABLE sbl-emd-graph-euclid.exe

#Make a combination of all the IFO so that there is 6 input files per run
IFO-ASSOC-RULE combinatorial 2

#Specify tuples of three input files corresponding to the vertices,
#the weights and the edges of a graph representing the cluster. The
#IFO arity of the program is six, meaning that two tuples will be
#combined to make the input of the program.
IFO (vertex-points-file, vertex-weights-file, edges-file) ".*MSW_chain_complex_" ("points\.txt", "weights\.txt", "edges\.txt")

NFO v

#Just gives a unique identifier in the output file names for each run.
NFO u
