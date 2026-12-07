#!/usr/bin/python3

import re  #regular expressions
import sys #misc system
import os
from optparse import OptionParser
import pdb
import time
import shutil
import SBL
import numpy as np
        
parser = OptionParser()
parser.add_option("-g","--graph", dest="graph", type="string", help="Graph file listing the transitions between minima")
parser.add_option("-n", dest="nbVertices", default=100, type="int",  help="Minimal number of vertices in the output graph")
parser.add_option("-d", dest="degree", default=10, type="int",  help="Maximal degree per vertex")
parser.add_option("-m","--minima", dest="minima", type="string", help="Points file listing the minima")
parser.add_option("-e","--energies-minima", dest="energies_minima", type="string", help="Energy file listing the minima")
parser.add_option("-t","--transitions", dest="transitions", type="string", help="Points file listing the transitions")
parser.add_option("-E","--energies-transitions", dest="energies_transitions", type="string", help="Energy file listing the transitions")

(options, args) = parser.parse_args()

if not options.graph:
    exit("Missing graph file")


mPoints = open(options.minima).readlines()
mEnergies = open(options.energies_minima).readlines()
tPoints = open(options.transitions).readlines()
tEnergies = open(options.energies_transitions).readlines()
    
fp = open(options.graph)
ts = []
T = {}
for line in fp:

    ms = line.replace("\n", "").split()
    m1 = int(ms[0])
    m2 = int(ms[1])
    ts.append((m1, m2))
    if m1 not in T:
        T[m1] = []
    T[m1].append(len(ts)-1)
    if m2 not in T:
        T[m2] = []
    T[m2].append(len(ts)-1)
fp.close()

minima = []
tts = {}
queue = [0]
while len(minima) < options.nbVertices:
    m = queue[0]
    queue.pop(0)
    if m in minima:
        continue
    minima.append(m)
    tts[m] = []

    #Compute probability of picking a node among the neighbors of m if we expect a degree d for m:
    candidates = []
    for t in T[m]:
        m2 = ts[t][0]
        if m == m2:
            m2 = ts[t][1]
        if m2 not in minima and m2 not in candidates:
            candidates.append(m2)

    n = len(candidates)
    if n == 0:
        continue
    d = options.degree
    p = float(d)/float(n)
    if p > 1:
        p = 1
    for m2 in candidates:
        if np.random.rand() <= p:
            queue.append(m2)
            tts[m].append(m2)
            tts[m2] = [m]
            
transitions = []
for m in minima:
    for t in T[m]:
        if ts[t][0] in minima and ts[t][1] in minima:
            transitions.append(t)
transitions = sorted(set(transitions))
    
print("%d minima and %d transitions" % (len(minima), len(transitions)))

fpmp = open("reduced_minima_points.txt", "w")
fpme = open("reduced_minima_energies.txt", "w")
fptp = open("reduced_transitions_points.txt", "w")
fpte = open("reduced_transitions_energies.txt", "w")
fpg = open("reduced_graph.txt", "w")

for m in minima:
    fpmp.write(mPoints[m])
    fpme.write(mEnergies[m])

for t in transitions:
    fptp.write(tPoints[t])
    fpte.write(tEnergies[t])
    fpg.write("%d %d\n" % (minima.index(ts[t][0]), minima.index(ts[t][1])))

fpmp.close()
fpme.close()
fptp.close()
fpte.close()
fpg.close()
