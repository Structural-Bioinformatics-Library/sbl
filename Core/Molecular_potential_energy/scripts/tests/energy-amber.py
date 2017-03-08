#!/usr/bin/python

import re  #regular expressions 
import sys #misc system
import os
import parmed as pmd
from parmed import gromacs, amber, unit as u
import simtk.openmm as mm
import simtk.openmm.app as app
from parmed.amber import AmberParameterSet
from parmed.charmm import CharmmParameterSet, CharmmPsfFile
import parmed.amber.readparm as readparm

from parmed.formats import pdb

fname_pdb = "ala5_autopsf.pdb"
fname_mol = "ala5_autopsf_amber.psf"
params = AmberParameterSet(["amber16/leap/lib/all_amino03.lib", "amber16/leap/parm/parm99.dat"])
gas = pmd.load_file(fname_mol)
crds = app.PDBFile(fname_pdb)

system = gas.createSystem(params)
integrator = mm.VerletIntegrator(1)
platform = mm.Platform.getPlatformByName('Reference')
sim = app.Simulation(gas.topology, system, integrator, platform)
sim.context.setPositions(crds.positions)

energies = pmd.openmm.utils.energy_decomposition(gas, sim.context)
for comp in energies:
    print(comp, energies[comp], "kCal per mole")


