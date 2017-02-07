#!/usr/bin/python

import re  #regular expressions 
import sys #misc system
import os
import parmed as pmd
from parmed import gromacs, amber, unit as u
import simtk.openmm as mm
import simtk.openmm.app as app
from parmed.charmm import CharmmParameterSet, CharmmPsfFile

from parmed.formats import pdb

fname = "par_all36_prot.prm"
fname_psf = "ala5_autopsf.psf"
fname_pdb = "ala5_autopsf.pdb"
if len(sys.argv) > 3:
    fname = sys.argv[1]
    fname_psf = sys.argv[2]
    fname_pdb = sys.argv[3]
params = CharmmParameterSet(fname)

gas = CharmmPsfFile(fname_psf)
crds = app.PDBFile(fname_pdb)

system = gas.createSystem(params)
integrator = mm.VerletIntegrator(0.001)
platform = mm.Platform.getPlatformByName('Reference')
sim = app.Simulation(gas.topology, system, integrator, platform)
sim.context.setPositions(crds.positions)

energies = pmd.openmm.utils.energy_decomposition(gas, sim.context)
for comp in energies:
    print(comp, energies[comp], "kCal per mole")


