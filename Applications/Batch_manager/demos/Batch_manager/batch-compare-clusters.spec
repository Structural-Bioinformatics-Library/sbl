#The executable.
EXECUTABLE sbl-emd-graph-euclid.exe

#We which to make all combinations of pairs of the next IFO
IFO-ASSOC-RULE combinatorial 2

IFO (vertex-points-file, vertex-weights-file, edges-file) "N\d+-d\d+.*persistence_0dot\d+" ("points\.txt", "weights\.txt", "edges\.txt")

NFO v
NFO u
NFO with-connectivity-constraints 1 0

