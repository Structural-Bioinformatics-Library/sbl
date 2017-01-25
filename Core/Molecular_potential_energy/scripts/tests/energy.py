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

def forcegroupify(system):
    forcegroups = {}
    for i in range(system.getNumForces()):
        force = system.getForce(i)
        force.setForceGroup(i)
        forcegroups[force] = i
    return forcegroups

def getEnergyDecomposition(context, forcegroups):
    energies = {}
    for f, i in forcegroups.items():
        energies[f] = context.getState(getEnergy=True, groups=2**i).getPotentialEnergy()
    return energies

params = CharmmParameterSet('par_all36_prot.prm')

gas = CharmmPsfFile('ala5_autopsf.psf')
crds = app.PDBFile('ala5_autopsf.pdb')

system = gas.createSystem(params, nonbondedMethod=app.NoCutoff,
                          constraints=app.HBonds, implicitSolvent=app.HCT,
                          implicitSolventSaltConc=0.1*u.moles/u.liter)

integrator = mm.LangevinIntegrator(300*u.kelvin,
                                   1.0/u.picoseconds,
                                   2.0*u.femtoseconds)
platform = mm.Platform.getPlatformByName('Reference')
sim = app.Simulation(gas.topology, system, integrator, platform)
sim.context.setPositions(crds.positions)

print(pmd.openmm.utils.energy_decomposition(gas, sim.context))


