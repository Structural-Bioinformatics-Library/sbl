

import sys, numpy
with open(sys.argv[1]) as fp:
    exps = [numpy.exp(-float(l)) for l in fp]
    vals = [v/numpy.sum(exps) for v in exps]
    for v in vals: print(v)
