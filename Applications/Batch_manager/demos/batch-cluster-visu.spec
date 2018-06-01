#The executable.
EXECUTABLE sbl-clusters-display.py

#There are two IFO for which we make a cartesian product
IFO-ASSOC-RULE cartesian-product 2

#All IFO for a specific run has to match the following regular expression
IFO-REGEX "N\d+-d\d+"

IFO f "k-points"
IFO (c,C) "persistence_0dot\d+" ("__clusters\.txt", "__centers\.txt")
