import os
import re
import pdb
import matplotlib.pyplot as plt
import numpy as np

def getenv_or_die(name):
    if not(name in os.environ.keys()):
        sys.exit(("The env. %s must be defined. exiting." % name))
    else:
        return os.environ.get(name)


def copy_selection_to_subdirectory(ofpath, odir):
    filenames = []
    with open(infile, "r") as f:
        for line in f:
            # find all tokens ending with .pdb
            matches = re.findall(r'\S+\.pdb', line)
            filenames.extend(matches)

    print(len(filenames))
    for f in filenames:
        cmd = "cp %s %s" % (f, odir)
        os.system(cmd)
#copy_selection_to_subdirectory("arity-based-selection.txt", "selection")

def load_distances(ifpath):
    assert(os.path.exists(ifpath))
    lines = open(ifpath).readlines()
    dico = {}
    for line in lines:
        aux = re.split(r'\s+', line.strip())
        if aux[0] != aux[1]:
            dico[ (min(aux[0], aux[1]), max(aux[0], aux[1])) ] = aux[2]
    return dico

def cmp(dico1, dico2):
    xx = []; yy = []
    for k,v in dico1.items():
        if k in dico2:
            xx.append(float(v)); yy.append( float(dico2[k]))
    print(len(xx),len(yy))

    r = np.corrcoef(np.array(xx), np.array(yy))
    print("Linear corr coeff ", r[0,1])

    plt.scatter(xx,yy)
    #plt.show()
    plt.savefig("test-cmp.png")
    plt.close()

ifpath1 = "%s/HSapiens/distances-emd.txt" % getenv_or_die("AFDB")
dists1 =  load_distances(ifpath1)
print(len(dists1))

ifpath2 = "%s/HSapiens/selection/distances-foldseek.txt" % getenv_or_die("AFDB")
dists2 =  load_distances(ifpath2)
print(len(dists2))

cmp(dists1, dists2)
