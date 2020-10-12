import sys, numpy
import os
import re

class TG_weights_from_normalized_boltzmann:
    @staticmethod
    def get_weights(ifname, odir=None):

        values = open(ifname).readlines()
        exps = [numpy.exp(-float(l)) for l in values]
        vals = [v/numpy.sum(exps) for v in exps]

        aux = os.path.split(ifname)
        ofname = aux[1]
        ofname = re.sub("\.[\w]+", "-weights.txt", ofname)

        if odir:
            ofname = "%s/%s" % (odir, ofname)

        ofp = open(ofname, "w")
        for v in vals: ofp.write( ("%s\n" % v) )
        ofp.close()
        print("Sum of values:%s" % sum(vals))
        return ofname
