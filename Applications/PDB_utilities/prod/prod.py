import os
import re
import pdb
import matplotlib.pyplot as plt
import numpy as np
import random
import shutil
import glob
import sys
import multiprocessing
import subprocess

"""
* emd2: do not normalize; compute distance cost/flow
* check why some kpax files are not found
"""

def getenv_or_die(name):
    if not(name in os.environ.keys()):
        sys.exit(("The env. %s must be defined. exiting." % name))
    else:
        return os.environ.get(name)

# prepare pdf files
#i################################################################################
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

# run kpax
#i################################################################################
def run_kpax_one(executable, *args):
    result = subprocess.run(
        [executable] + list(args),
        capture_output=True, text=True
    )
    return result.stdout.strip()

def kpax_run(dpath, dpath_out):
    exe = shutil.which("sbl-kpax-iterative-alignment.exe")
    exe = "sbl-kpax-iterative-alignment.exe"

    pdbs = glob.glob(os.path.join(dpath, "*.pdb"))
    n = 4
    N = n*(n-1)/2
    subset = random.sample(pdbs, n)

    commands = []
    for i in range(0, n-1):
        fpath_i = subset[i]
        assert(os.path.exists(fpath_i))

        for j in range(i+1, n):
            fpath_j = subset[j]
            assert(os.path.exists(fpath_j))

            fname_i = os.path.split(subset[i])[1]; fname_i = re.sub(r"\.pdb", "", fname_i)
            fname_j = os.path.split(subset[j])[1]; fname_j = re.sub(r"\.pdb", "", fname_j)
            tmp = fname_i + "__" + fname_j

            cmd = [exe, "-f", subset[i], "-f", subset[j],  "--load-chains", "A", "--load-chains", "A",  "--log",  "-d", dpath_out, "-o", tmp]
            commands.append(cmd)

    with multiprocessing.Pool() as pool:
        # NB: starmap unpacks commands into (i) first arg: "ls" (ii) remaining args: arg1, arg2...
        print("here",commands)
        results = pool.starmap(run_kpax_one, commands)  # each pair = (executable, arg1, arg2, ...)
    print(results)
    print(len(results))

def kpax_stats(dpath_out):
    logs = glob.glob(os.path.join(dpath_out, "*__log.txt"))
    print("Found num logs ", len(logs))
    for res_file in logs:

        fname = os.path.split(res_file.strip())[1]
        parts = re.match(r'(.+?)__(.+?)__', fname)
        if parts:
            one = parts.group(1); two = parts.group(2)
            print(one, two)

        lines =  open(res_file).readlines()
        for line in lines:
            match = re.search(r'Alignment lRMSD\s*:\s*([0-9]*\.?[0-9]+)', line)
            if match:
                value = float(match.group(1))
                print(one, two, value)

dpath = "%s/HSapiens/selection" % getenv_or_die("AFDB")
dpath_out = dpath + "/kpax"
kpax_run(dpath, dpath_out)
#kpax_stats(dpath_out)

# compare 2 distance maps
#i################################################################################
def load_distances(ifpath):
    assert(os.path.exists(ifpath))
    lines = open(ifpath).readlines()
    dico = {}
    for line in lines:
        aux = re.split(r'\s+', line.strip())
        if aux[0] != aux[1]:
            dico[ (min(aux[0], aux[1]), max(aux[0], aux[1])) ] = aux[2]
    return dico

def cmp_two_distance_dicos(dico1, dico2):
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
    cmp_two_distance_dicos(dists1, dists2)






## cmp EMD and FoldSeek
ifpath1 = "%s/HSapiens/distances-emd.txt" % getenv_or_die("AFDB")
ifpath2 = "%s/HSapiens/selection/distances-foldseek.txt" % getenv_or_die("AFDB")
#cmp(ifpath1, ifpath2)
