#!/usr/bin/python

import re  #regular expressions
import sys #misc system
import os
from optparse import OptionParser
import pdb
import time
import shutil
import SBL

class UnionFind:

    def __init__(self):

        self.data = {}
        self.parents = []
        self.ranks = []
        self.nbcc = 0
        
    def makeSet(self, val):
        u = len(self.parents)
        self.data[val] = u
        self.ranks.append(0)
        self.parents.append(u)
        self.nbcc += 1
        return u
    
    def findSet(self, u):
        if self.parents[u] != u:
            self.parents[u] = self.findSet(self.parents[u])
        return self.parents[u]

    def unionSets(self, u, v):
        lu = self.findSet(u)
        lv = self.findSet(v)

        if lu == lv:
            return lu
        elif self.ranks[lu] > self.ranks[lv]:
            self.nbcc -=1
            self.parents[lv] = lu
            return lu
        elif self.ranks[lv] > self.ranks[lu]:
            self.nbcc -= 1
            self.parents[lu] = lv
            return lv
        else:
            self.nbcc -= 1
            self.ranks[lu] += 1
            self.parents[lv] = lu
            return lu

        
parser = OptionParser()
parser.add_option("-g","--graph", dest="graph", type="string", help="Graph file listing the transitions between minima")
parser.add_option("-n", dest="nbVertices", default=100, type="int",  help="Minimal number of vertices in the output graph")

(options, args) = parser.parse_args()

if not options.graph:
    exit("Missing graph file")

fp = open(options.graph)
ts = 0
transitions = []
uf = UnionFind()
for line in fp:

    if len(uf.data) >= options.nbVertices and uf.nbcc == 1:
        break
    
    ms = line.replace("\n", "").split()
    m1 = int(ms[0])
    m2 = int(ms[1])

    if m1 not in uf.data:
        u1 = uf.makeSet(m1)
    else:
        u1 = uf.data[m1]
        
    if m2 not in uf.data:
        u2 = uf.makeSet(m2)
    else:
        u2 = uf.data[m2]

    uf.unionSets(u1, u2)
    
    transitions.append(ts)
    ts += 1
    
fp.close()
print("%d minima and %d transitions" % (len(uf.data), len(transitions))
