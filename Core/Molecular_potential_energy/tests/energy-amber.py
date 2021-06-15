#!/usr/bin/python3

import re  #regular expressions 
import sys #misc system
import os
import parmed as pmd
from parmed import gromacs, amber, unit as u
import simtk.openmm as mm
import simtk.openmm.app as app
from parmed.amber import AmberParm, AmberParameterSet, LoadParm
import parmed.amber.readparm as readparm

from parmed.formats import pdb

fname_leap = "leaprc.protein.ff14SB"
fname_pdb = "ala5.pdb"

if len(sys.argv) > 1:
    fname_leap = sys.argv[1]
if len(sys.argv) > 2:
    fname_pdb = sys.argv[2]

fp = open("cmds.txt", "w")
fp.write("x = loadpdb %s\n" % fname_pdb)
fp.write("saveamberparm x x.top x.crd\n")
fp.write("quit\n")
fp.close()

cmd = "tleap -s -f %s -f cmds.txt > out.log 2> err.log" % fname_leap
print(cmd)
os.system(cmd)
    
gas = AmberParm("x.top", "x.crd")
system = gas.createSystem()
integrator = mm.VerletIntegrator(1)
platform = mm.Platform.getPlatformByName('Reference')
sim = app.Simulation(gas.topology, system, integrator, platform)
#Converts angstrom to nanometers
coordinates = gas.coordinates*0.1
sim.context.setPositions(coordinates)

energies = pmd.openmm.utils.energy_decomposition(gas, sim.context)
for comp in energies:
    print(comp, energies[comp], "kCal per mole")

os.system("rm x.top x.crd cmds.txt out.log err.log")
