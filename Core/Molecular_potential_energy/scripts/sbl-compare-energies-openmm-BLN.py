#!/usr/bin/env python3

"""Compares the BLN energies computed by the SBL (sbl-energy-BLN) and by OpenMM, term by term.

OpenMM has no BLN force field: this script builds the BLN potential with OpenMM's custom forces, from the
published definition of the model, and not from the SBL's file data/force-fields/bln69.xml. The definition is that of
Oakley, Wales and Johnston (J. At. Mol. Opt. Phys. 2012, and J. Phys. Chem. B 115, 11525, 2011), which is
the one GMIN computes (GMIN/source/BLN.f90, keyword BLN), in reduced units (sigma = epsilon = 1):

  V = 1/2 Kr sum_i (R_i,i+1 - 1)^2                      Kr = 231.2
    + 1/2 Kt sum_i (theta_i - theta_e)^2                Kt = 20, theta_e = 1.8326 rad
    + sum_i A_i (1 + cos phi_i) + B_i (1 + cos 3 phi_i)  A = 0, B = 0.2 if two or more of the four beads
                                                         are N, else A = B = 1.2
    + 4 sum_{i, j >= i+2} C_ij [(1/R_ij)^12 - D_ij (1/R_ij)^6]
                                                         B-B: C = D = 1; L-L, L-B: C = 2/3, D = -1;
                                                         N with any bead: C = 1, D = 0

The nonbonded sum starts at j = i + 2: the 1-3 pairs are counted, as in GMIN.

  sbl-compare-energies-openmm-BLN.py [conformations.txt] [--ff bln69.xml] [--sequence BLN...] [--exe EXE]
                                     [--tol 1e-5] [--minimize]

The conformations file is that of sbl-energy-BLN (one per line: the number of coordinates, then the
coordinates); by default data/bln.txt. With --minimize, OpenMM also minimizes each conformation and prints
the energy of the local minimum it reaches.

The exit code is 1 if a term differs by more than --tol (in epsilon), or if a number of tuples differs.
"""

import argparse
import math
import os
import resource
import subprocess
import sys

import openmm
from openmm import unit

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
PACKAGE_DIR = os.path.dirname(SCRIPT_DIR)
REPOSITORY_DIR = os.path.dirname(os.path.dirname(PACKAGE_DIR))

MEMORY_LIMIT = 4 * 1024 ** 3  # bytes, for the SBL program

# B9 N3 (LB)4 N3 B9 N3 (LB)4 N3 B9 N3 (LB)5 L
BLN69 = "B" * 9 + "N" * 3 + "LB" * 4 + "N" * 3 + "B" * 9 + "N" * 3 + "LB" * 4 + "N" * 3 + "B" * 9 + "N" * 3 + "LB" * 5 + "L"

K_R = 231.2
K_THETA = 20.0
THETA_E = 1.8326

TERMS = ["bonds", "angles", "propers", "lennard_jones", "total"]


# The BLN model
###############################################################################

def dihedral_coefficients(quartet):
    """(A, B) of the dihedral of four successive beads."""
    return (0.0, 0.2) if quartet.count("N") >= 2 else (1.2, 1.2)


def pair_coefficients(a, b):
    """(C, D) of a nonbonded pair of beads."""
    if "N" in (a, b):
        return 1.0, 0.0
    if a == "B" and b == "B":
        return 1.0, 1.0
    return 2.0 / 3.0, -1.0


def make_system(sequence):
    """The OpenMM system of the chain, one force group per term (lengths in nm = sigma, energies in
    kJ/mol = epsilon)."""
    n = len(sequence)
    system = openmm.System()
    for _ in range(n):
        system.addParticle(1.0)

    bonds = openmm.CustomBondForce("0.5*kr*(r-1)^2")
    bonds.addGlobalParameter("kr", K_R)
    for i in range(n - 1):
        bonds.addBond(i, i + 1, [])
    bonds.setForceGroup(0)

    angles = openmm.CustomAngleForce("0.5*kt*(theta-theta_e)^2")
    angles.addGlobalParameter("kt", K_THETA)
    angles.addGlobalParameter("theta_e", THETA_E)
    for i in range(n - 2):
        angles.addAngle(i, i + 1, i + 2, [])
    angles.setForceGroup(1)

    propers = openmm.CustomTorsionForce("a*(1+cos(theta))+b*(1+cos(3*theta))")
    propers.addPerTorsionParameter("a")
    propers.addPerTorsionParameter("b")
    for i in range(n - 3):
        propers.addTorsion(i, i + 1, i + 2, i + 3, list(dihedral_coefficients(sequence[i:i + 4])))
    propers.setForceGroup(2)

    pairs = openmm.CustomBondForce("4*c*(1/r^12-d/r^6)")
    pairs.addPerBondParameter("c")
    pairs.addPerBondParameter("d")
    for i in range(n - 2):
        for j in range(i + 2, n):
            pairs.addBond(i, j, list(pair_coefficients(sequence[i], sequence[j])))
    pairs.setForceGroup(3)

    for force in (bonds, angles, propers, pairs):
        system.addForce(force)
    counts = {"particles": n, "bonds": n - 1, "angles": n - 2, "propers": n - 3}
    return system, counts


def openmm_terms(context, coordinates):
    """Energies of the terms (epsilon) at the coordinates (flat list, sigma)."""
    positions = [openmm.Vec3(*coordinates[3 * i:3 * i + 3]) for i in range(len(coordinates) // 3)]
    context.setPositions(positions * unit.nanometer)
    energies = {}
    for name, group in (("bonds", 0), ("angles", 1), ("propers", 2), ("lennard_jones", 3)):
        state = context.getState(getEnergy=True, groups={group})
        energies[name] = state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
    energies["total"] = sum(energies[t] for t in TERMS[:-1])
    return energies


def openmm_minimum(context, coordinates):
    """Energy (epsilon) of the local minimum OpenMM reaches from the coordinates."""
    positions = [openmm.Vec3(*coordinates[3 * i:3 * i + 3]) for i in range(len(coordinates) // 3)]
    context.setPositions(positions * unit.nanometer)
    openmm.LocalEnergyMinimizer.minimize(context, 1e-8, 0)
    state = context.getState(getEnergy=True)
    return state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)


def read_conformations(fname):
    conformations = []
    with open(fname) as f:
        for line in f:
            fields = line.split()
            if not fields:
                continue
            n = int(fields[0])
            if len(fields) != n + 1:
                sys.exit("%s: a line has %d coordinates, announces %d" % (fname, len(fields) - 1, n))
            conformations.append([float(x) for x in fields[1:]])
    return conformations


# SBL
###############################################################################

def limit_memory():
    resource.setrlimit(resource.RLIMIT_AS, (MEMORY_LIMIT, MEMORY_LIMIT))


def sbl_terms(exe, fname_points, ff_file):
    """For each conformation, the energies and the numbers of tuples printed by sbl-energy-BLN."""
    result = subprocess.run([exe, "-C", fname_points, "--ff", ff_file, "--counts"],
                            capture_output=True, text=True, timeout=600, preexec_fn=limit_memory)
    if result.returncode != 0:
        sys.exit("%s failed (code %d):\n%s%s" % (exe, result.returncode, result.stdout, result.stderr))
    sys.stderr.write(result.stderr)
    conformations = []
    for line in result.stdout.splitlines():
        fields = line.split()
        if len(fields) != 2:
            continue
        name, value = fields
        if name == "conformation":
            conformations.append(({}, {}))
        elif conformations:
            try:
                if name.startswith("n_"):
                    conformations[-1][1][name[2:]] = int(value)
                else:
                    conformations[-1][0][name] = float(value)
            except ValueError:
                continue
    return conformations


def default_exe(name):
    build_dir = os.environ.get("SBL_BUILD_DIR", os.path.join(REPOSITORY_DIR, "build"))
    return os.path.join(build_dir, "Core", "Molecular_potential_energy", "src", "Molecular_potential_energy", name)


# main
###############################################################################

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("points", nargs="?", default=os.path.join(PACKAGE_DIR, "data", "bln.txt"),
                        help="Conformations, one per line (default: data/bln.txt)")
    parser.add_argument("--ff", default=os.path.join(PACKAGE_DIR, "data", "force-fields", "bln69.xml"),
                        help="Force field file read by the SBL (default: data/force-fields/bln69.xml)")
    parser.add_argument("--sequence", default=BLN69, help="Sequence of beads (default: BLN69)")
    parser.add_argument("--exe", default=default_exe("sbl-energy-BLN.exe"), help="SBL program (default: in $SBL_BUILD_DIR, else build/)")
    parser.add_argument("--tol", type=float, default=1e-5, help="Tolerance per term, in epsilon (default 1e-5; the SBL prints 6 decimals)")
    parser.add_argument("--minimize", action="store_true", help="Also print the energy of the local minimum OpenMM reaches")
    args = parser.parse_args()

    conformations = read_conformations(args.points)
    for coordinates in conformations:
        if len(coordinates) != 3 * len(args.sequence):
            sys.exit("%s: %d coordinates for a sequence of %d beads" % (args.points, len(coordinates), len(args.sequence)))

    system, omm_counts = make_system(args.sequence)
    context = openmm.Context(system, openmm.VerletIntegrator(0.001), openmm.Platform.getPlatformByName("Reference"))
    sbl = sbl_terms(args.exe, args.points, args.ff)
    if len(sbl) != len(conformations):
        sys.exit("the SBL printed %d conformations, the file has %d" % (len(sbl), len(conformations)))

    ok = True
    print("%-4s %-14s %16s %16s %12s  %s" % ("conf", "term (epsilon)", "SBL", "OpenMM", "SBL-OpenMM", "status"))
    for k, coordinates in enumerate(conformations):
        sbl_energies, sbl_counts = sbl[k]
        omm = openmm_terms(context, coordinates)
        for term in TERMS:
            s, o = sbl_energies.get(term), omm[term]
            if s is None:
                print("%-4d %-14s %16s %16.6f %12s  %s" % (k, term, "-", o, "-", "MISSING"))
                ok = False
                continue
            good = abs(s - o) <= args.tol
            ok = ok and good
            print("%-4d %-14s %16.6f %16.6f %12.2e  %s" % (k, term, s, o, s - o, "ok" if good else "DIFFERS"))
        for name, n in omm_counts.items():
            if sbl_counts.get(name) != n:
                print("%-4d n_%-12s %16s %16d  DIFFERS" % (k, name, sbl_counts.get(name), n))
                ok = False
        if args.minimize:
            print("%-4d %-14s %16s %16.6f" % (k, "local minimum", "", openmm_minimum(context, coordinates)))
    print("all terms agree" if ok else "some terms differ")
    sys.exit(0 if ok else 1)
