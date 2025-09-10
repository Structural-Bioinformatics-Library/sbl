import os
import re
import pdb
import matplotlib.pyplot as plt
import numpy as np
import random
import shutil
import glob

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

def cmp_dicos(dico1, dico2):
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

def cmp(ifpath1, ifpath2):
    dists1 =  load_distances(ifpath1)
    print(len(dists1))
    dists2 =  load_distances(ifpath2)
    print(len(dists2))
    cmp_dicos(dists1, dists2)


def compute_kpax(dpath):
    exe = shutil.which("sbl-kpax-iterative-alignment.exe")

    pdbs = glob.glob(os.path.join(dpath, "*.pdb"))
    n = 100
    N = n*(n-1)/2
    subset = random.sample(pdbs, n)

    for i in range(0, n-1):
        for j in range(i+1, n):
            tmp = "tmp"
            cmd = [exe, "-f", subset[i], "-f", subset[j],  "--load-chains", "A", "--load-chains", "A",  "--log",  "-o", tmp]
            print(cmd)


    logs = glob.glob(os.path.join(dpath, "*__log.txt"))
    print("n N logs ", n, N, len(logs))





## cmp EMD and FoldSeek
ifpath1 = "%s/HSapiens/distances-emd.txt" % getenv_or_die("AFDB")
ifpath2 = "%s/HSapiens/selection/distances-foldseek.txt" % getenv_or_die("AFDB")
#cmp(ifpath1, ifpath2)

dpath = "%s/HSapiens/selection" % getenv_or_die("AFDB")
compute_kpax(dpath)
