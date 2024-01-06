#! /usr/bin/python

import os

def model(pdbid, chain, dvalues):
    res = "%s-all.txt" % pdbid
    cmd = "rm " + res

    if os.path.exists(res):
        os.system(cmd)

    for i in range(0, len(dvalues)):
        cmd = "sbl-spectrus-run.py -f %s.pdb -c %s --d0 %s >> %s" % (pdbid, chain, dvalues[i], res)
        os.system(cmd)
        print(cmd)

    cmd = "ack --no-color \"view best\" " + res
    lines = os.popen(cmd).readlines()
    for line in lines:
        print(line)

    cmd = "ack --no-color quality " + res
    lines = os.popen(cmd).readlines()
    for line in lines:
        print(line)



dvalues = [0, 3.5, 7]
model("1l96", 'A', dvalues)
