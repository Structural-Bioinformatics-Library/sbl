#!/usr/bin/env python3

"""Compares the energies of a protein computed by the SBL (Molecular_potential_energy) and by OpenMM, term by term.

Each input PDB is prepared by default by sbl-pdb-fix-atomic-completeness.py (PDBFixer, then the hydrogens of the force
field added by OpenMM's Modeller), written to a file, and that file is given to both codes: they read the same
atoms and the same coordinates.

  sbl-compare-energies-openmm.py protein.pdb [other.pdb ...] [--ff amber|amber-ff19sb|charmm] [--ff-file FILE]
                                 [--openmm-ff-file FILE] [--exe EXE] [--as-is] [--pH 7.0] [--out-dir DIR] [--tol 1e-3]
                                 [--time]

Force fields:
  - amber: both codes read the same file, data/force-fields/amber-ff14sb.xml (= OpenMM's amber14/protein.ff14SB.xml);
  - amber-ff19sb: data/force-fields/amber-ff19sb.xml (= OpenMM's amber19/protein.ff19SB.xml), with the SBL's Amber program;
  - charmm: both codes read the same file, data/force-fields/charmm36.xml (= OpenMM's charmm36.xml). OpenMM reads
    the histidines named HIS (it does not know the CHARMM name HSE).

The exit code is 1 if a compared term differs by more than --tol kcal/mol, or if a number of tuples
differs. A term of OpenMM that the SBL program does not print is shown, not compared.

With --time, the time of one evaluation of the total energy (loading excluded, best of several runs) is also
given, for the SBL program and for OpenMM on its Reference platform (double precision, one thread, as the
SBL), and on its CPU platform with one thread and with all of them. OpenMM computes the energy of the system
it builds from the force field file, without cutoff.
"""

import argparse
import importlib.util
import io
import os
import re
import resource
import subprocess
import sys
import tempfile
import time

import openmm
from openmm import app, unit

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
PACKAGE_DIR = os.path.dirname(SCRIPT_DIR)
REPOSITORY_DIR = os.path.dirname(os.path.dirname(PACKAGE_DIR))

MEMORY_LIMIT = 4 * 1024 ** 3  # bytes, for the SBL program

# The preparation of the input: sbl-pdb-fix-atomic-completeness.py, of the package PDB_utilities: next to this
# script once installed (in $SBL_DIR_INSTALL/bin), else in the source tree
_FIX_NAME = "sbl-pdb-fix-atomic-completeness.py"
_fix_candidates = [os.path.join(SCRIPT_DIR, _FIX_NAME),
                   os.path.join(REPOSITORY_DIR, "Applications", "PDB_utilities", "scripts", _FIX_NAME)]
if os.environ.get("SBL_DIR"):
    _fix_candidates.append(os.path.join(os.environ["SBL_DIR"], "Applications", "PDB_utilities", "scripts", _FIX_NAME))
_fix_file = next((f for f in _fix_candidates if os.path.isfile(f)), None)
if _fix_file is None:
    raise SystemExit("%s not found (looked for %s)" % (_FIX_NAME, ", ".join(_fix_candidates)))
_spec = importlib.util.spec_from_file_location("sbl_fix_pdb", _fix_file)

sbl_fix_pdb = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(sbl_fix_pdb)


# OpenMM
###############################################################################

def read_pdb_for_openmm(fname_pdb):
    """The PDB file, its histidines named HIS: OpenMM does not know the CHARMM name HSE (its pdbNames.xml
    has HSD and HSP only), and then misses the bonds of the residue. It finds the variant from the
    hydrogens."""
    with open(fname_pdb) as f:
        lines = [line[:17] + "HIS" + line[20:] if line.startswith(("ATOM", "HETATM", "TER")) and line[17:20] in ("HSD", "HSE", "HSP")
                 else line for line in f]
    return app.PDBFile(io.StringIO("".join(lines)))


def get_group_energies(system, positions, groups):
    """Energy in kcal/mol of each force group of groups, platform Reference."""
    integrator = openmm.VerletIntegrator(0.001)
    context = openmm.Context(system, integrator, openmm.Platform.getPlatformByName("Reference"))
    context.setPositions(positions)
    return {g: context.getState(getEnergy=True, groups={g}).getPotentialEnergy().value_in_unit(unit.kilocalories_per_mole)
            for g in groups}


def openmm_terms(fname_pdb, ff_file):
    """Energies (kcal/mol) and numbers of tuples of each term, OpenMM with the force field file ff_file,
    on the coordinates of the file (the SBL reads them as doubles too, since 22 October 2026).

    Terms: bonds, angles, propers, impropers, lennard_jones, coulomb, and, with CHARMM, urey_bradley
    (the pairs of the HarmonicBondForce that are not bonded) and cmap. The impropers are those of the
    PeriodicTorsionForce whose atoms are not a chain of bonds, and those of a CustomTorsionForce
    (harmonic impropers of CHARMM). The Lennard-Jones energy is that of the NonbondedForce without
    charges, plus that of the CustomNonbondedForce and CustomBondForce of the LennardJonesForce of
    CHARMM (pairs, and 1-4 pairs with their own sigma and epsilon)."""
    pdb = read_pdb_for_openmm(fname_pdb)
    system = app.ForceField(ff_file).createSystem(pdb.topology, nonbondedMethod=app.NoCutoff, constraints=None,
                                                  rigidWater=False, removeCMMotion=False)
    bonded = set()
    neighbors = [[] for a in pdb.topology.atoms()]
    for bond in pdb.topology.bonds():
        bonded.add((bond[0].index, bond[1].index))
        bonded.add((bond[1].index, bond[0].index))
        neighbors[bond[0].index].append(bond[1].index)
        neighbors[bond[1].index].append(bond[0].index)

    groups = {"bonds": 1, "angles": 2, "propers": 3, "impropers": 4, "non_bonded": 5, "other": 6,
              "urey_bradley": 7, "cmap": 8, "lennard_jones_custom": 9}
    terms = {}   # term -> force group
    counts = {"particles": system.getNumParticles(),
              "disulfide bonds": sum(1 for a, b in pdb.topology.bonds() if a.name == "SG" and b.name == "SG")}
    improper_tuples = set()
    other = []
    for i in reversed(range(system.getNumForces())):
        force = system.getForce(i)
        if isinstance(force, openmm.HarmonicBondForce):
            # Split into bonds and Urey-Bradley terms (CHARMM: 1-3 pairs, in the same force)
            bonds, urey_bradley = openmm.HarmonicBondForce(), openmm.HarmonicBondForce()
            for t in range(force.getNumBonds()):
                a, b, length, k = force.getBondParameters(t)
                (bonds if (a, b) in bonded else urey_bradley).addBond(a, b, length, k)
            system.removeForce(i)
            bonds.setForceGroup(groups["bonds"])
            system.addForce(bonds)
            terms["bonds"] = groups["bonds"]
            counts["bonds"] = bonds.getNumBonds()
            if urey_bradley.getNumBonds() > 0:
                urey_bradley.setForceGroup(groups["urey_bradley"])
                system.addForce(urey_bradley)
                terms["urey_bradley"] = groups["urey_bradley"]
                counts["urey_bradley"] = urey_bradley.getNumBonds()
        elif isinstance(force, openmm.HarmonicAngleForce):
            force.setForceGroup(groups["angles"])
            terms["angles"] = groups["angles"]
            counts["angles"] = force.getNumAngles()
        elif isinstance(force, openmm.PeriodicTorsionForce):
            # Split into propers (a-b, b-c, c-d bonded) and impropers
            propers, impropers = openmm.PeriodicTorsionForce(), openmm.PeriodicTorsionForce()
            proper_tuples = set()
            for t in range(force.getNumTorsions()):
                a, b, c, d, n, phase, k = force.getTorsionParameters(t)
                if (a, b) in bonded and (b, c) in bonded and (c, d) in bonded:
                    propers.addTorsion(a, b, c, d, n, phase, k)
                    proper_tuples.add(min((a, b, c, d), (d, c, b, a)))
                else:
                    impropers.addTorsion(a, b, c, d, n, phase, k)
                    improper_tuples.add(tuple(sorted((a, b, c, d))))
            system.removeForce(i)
            propers.setForceGroup(groups["propers"])
            impropers.setForceGroup(groups["impropers"])
            system.addForce(propers)
            system.addForce(impropers)
            terms["propers"], terms["impropers"] = groups["propers"], groups["impropers"]
            counts["propers with k != 0"] = len(proper_tuples)
        elif isinstance(force, openmm.CustomTorsionForce):
            # Harmonic impropers (CHARMM)
            for t in range(force.getNumTorsions()):
                improper_tuples.add(tuple(sorted(force.getTorsionParameters(t)[:4])))
            force.setForceGroup(groups["impropers"])
            terms["impropers"] = groups["impropers"]
        elif isinstance(force, openmm.CMAPTorsionForce):
            force.setForceGroup(groups["cmap"])
            terms["cmap"] = groups["cmap"]
            counts["cmap"] = force.getNumTorsions()
        elif isinstance(force, openmm.NonbondedForce):
            force.setForceGroup(groups["non_bonded"])
            terms["non_bonded"] = groups["non_bonded"]
        elif isinstance(force, (openmm.CustomNonbondedForce, openmm.CustomBondForce)) \
                and re.search(r"acoef|epsilon", force.getEnergyFunction()):
            # Lennard-Jones of the LennardJonesForce (CHARMM): pairs, with NBFIX, and 1-4 pairs
            force.setForceGroup(groups["lennard_jones_custom"])
            terms["lennard_jones_custom"] = groups["lennard_jones_custom"]
        else:
            force.setForceGroup(groups["other"])
            terms["other"] = groups["other"]
            other.append(force.__class__.__name__)
    if "impropers" in terms:
        counts["impropers"] = len(improper_tuples)
    # The dihedrals of the bond graph, those the SBL visits (OpenMM keeps only the k != 0 ones)
    counts["propers"] = sum(1 for b in range(len(neighbors)) for c in neighbors[b] if b < c
                            for a in neighbors[b] if a != c for d in neighbors[c] if d != b and d != a)

    # LJ: the same system without charges; Coulomb: the rest of the non-bonded energy
    no_charges = openmm.XmlSerializer.clone(system)
    for force in no_charges.getForces():
        if isinstance(force, openmm.NonbondedForce):
            for p in range(force.getNumParticles()):
                q, sigma, epsilon = force.getParticleParameters(p)
                force.setParticleParameters(p, 0., sigma, epsilon)
            for e in range(force.getNumExceptions()):
                p1, p2, qq, sigma, epsilon = force.getExceptionParameters(e)
                force.setExceptionParameters(e, p1, p2, 0., sigma, epsilon)

    def get_energies(positions):
        energies = get_group_energies(system, positions, set(terms.values()))
        energies = {term: energies[g] for term, g in terms.items()}
        energies["lennard_jones"] = get_group_energies(no_charges, positions, {groups["non_bonded"]})[groups["non_bonded"]]
        energies["coulomb"] = energies.pop("non_bonded") - energies["lennard_jones"]
        energies["lennard_jones"] += energies.pop("lennard_jones_custom", 0.)
        energies["total"] = sum(energies.values())
        return energies

    return get_energies(pdb.positions), counts, other


def best_time_ms(f):
    """The time of one call of f, in milliseconds, measured as by the SBL programs (Energy_program.hpp): the
    best of the runs that fit in about one second, at least 3 and at most 100, after a first run (also timed)."""
    def run():
        start = time.perf_counter()
        f()
        return (time.perf_counter() - start) * 1e3
    best = run()
    for _ in range(min(max(int(1000. / max(best, 1e-3)), 3), 100)):
        best = min(best, run())
    return best


# The OpenMM platforms timed: name, properties, label
OPENMM_PLATFORMS = [("Reference", {}, "OpenMM Reference"),
                    ("CPU", {"Threads": "1"}, "OpenMM CPU, 1 thread"),
                    ("CPU", {}, "OpenMM CPU, %s threads")]


def openmm_times(fname_pdb, ff_file):
    """The time (ms) of one evaluation of the total energy by OpenMM, on each platform of OPENMM_PLATFORMS
    that is available: [(label, time)]."""
    pdb = read_pdb_for_openmm(fname_pdb)
    system = app.ForceField(ff_file).createSystem(pdb.topology, nonbondedMethod=app.NoCutoff, constraints=None,
                                                  rigidWater=False, removeCMMotion=False)
    times = []
    for name, properties, label in OPENMM_PLATFORMS:
        try:
            platform = openmm.Platform.getPlatformByName(name)
        except Exception:
            continue
        context = openmm.Context(system, openmm.VerletIntegrator(0.001), platform, properties)
        context.setPositions(pdb.positions)
        if "%s" in label:
            label = label % platform.getPropertyValue(context, "Threads")
        times.append((label, best_time_ms(lambda: context.getState(getEnergy=True))))
    return times


# SBL
###############################################################################

def limit_memory():
    resource.setrlimit(resource.RLIMIT_AS, (MEMORY_LIMIT, MEMORY_LIMIT))


def sbl_terms(exe, fname_pdb, ff_file, timeout, with_time=False):
    """Energies (kcal/mol), numbers of tuples, and with with_time the time of one evaluation of the total
    energy (ms, else None) printed by the SBL program, for the first conformation."""
    result = subprocess.run([exe, "-s", fname_pdb, "--ff", ff_file, "--counts"] + (["--time"] if with_time else []),
                            capture_output=True, text=True, timeout=timeout, preexec_fn=limit_memory)
    if result.returncode != 0:
        sys.exit("%s failed (code %d) on %s:\n%s%s" % (exe, result.returncode, fname_pdb, result.stdout, result.stderr))
    energies, counts, time_ms = {}, {}, None
    for line in result.stdout.splitlines():
        fields = line.split()
        if len(fields) != 2:
            continue   # messages of the loaders
        name, value = fields
        if name == "conformation":
            if value != "0":
                break   # next conformation
            continue
        try:
            if name.startswith("n_"):
                counts[name[2:]] = int(value)
            elif name == "time_total_ms":
                time_ms = float(value)
            else:
                energies[name] = float(value)
        except ValueError:
            continue
    # The warnings, without the progress messages of the loaders
    for line in result.stderr.splitlines():
        if not re.fullmatch(r"[A-Z0-9]{1,4} -?\d+|Building a protein", line.strip()):
            sys.stderr.write(line + "\n")
    return energies, counts, time_ms


# Report
###############################################################################

def report(fname_pdb, sbl, openmm_values, tol):
    """Prints the comparison; returns True if every compared term agrees within tol."""
    (sbl_energies, sbl_counts, _), (omm_energies, omm_counts, other) = sbl, openmm_values
    ok = True
    print("== %s" % fname_pdb)
    print("%-26s %18s %18s %14s %10s  %s" % ("term (kcal/mol)", "SBL", "OpenMM", "SBL-OpenMM", "rel.", "status"))

    def row(term, s, o, compared=True, note=""):
        nonlocal ok
        if s is None:
            print("%-26s %18s %18.6f %14s %10s  %s" % (term, "-", o, "-", "-", note))
            return
        delta = s - o
        rel = "%10.2e" % (delta / abs(o)) if o != 0 else "%10s" % "-"
        status = note
        if compared:
            good = abs(delta) <= tol
            ok = ok and good
            status = "ok" if good else "DIFFERS"
        print("%-26s %18.6f %18.6f %14.6f %s  %s" % (term, s, o, delta, rel, status))

    def omm_row(term, compared=True, note=""):
        row(term, sbl_energies.get(term) if compared else None, omm_energies[term], compared, note)

    # The terms of OpenMM, in this order; those the SBL program does not print are shown, not compared
    missing = [term for term in ("impropers", "cmap") if term in omm_energies and term not in sbl_energies]
    for term in ("bonds", "angles", "urey_bradley", "propers", "impropers", "cmap", "lennard_jones", "coulomb"):
        if term in missing:
            omm_row(term, compared=False, note="not computed by the SBL")
        elif term in omm_energies:
            omm_row(term)
    if "other" in omm_energies:
        omm_row("other", compared=False, note="OpenMM forces: " + ", ".join(other))
    def without_missing(energies):
        return energies["total"] - sum(energies[term] for term in missing) - energies.get("other", 0.)
    if missing:
        row("total", sbl_energies["total"], omm_energies["total"], compared=False, note="OpenMM with " + ", ".join(missing))
        row("total w/o " + ", ".join(missing), sbl_energies["total"], without_missing(omm_energies))
    else:
        row("total", sbl_energies["total"], without_missing(omm_energies))

    print("%-26s %18s %18s" % ("tuples", "SBL", "OpenMM"))
    for name in ("particles", "bonds", "angles", "urey_bradley", "propers", "propers with k != 0", "impropers", "cmap",
                 "disulfide bonds"):
        if name in ("urey_bradley", "cmap") and name not in omm_counts:
            continue
        s, o = sbl_counts.get(name, "-"), omm_counts.get(name, 0)
        if name == "propers with k != 0":
            status = "OpenMM, information (the SBL visits every dihedral of the bond graph)"
        elif name == "urey_bradley":
            status = "OpenMM, information (the SBL visits every angle)"
        elif name == "disulfide bonds":
            status = "OpenMM, information (the SBL bonds the SG of the SSBOND records, typed CYX)" if o else ""
        else:
            status = "ok" if s == o else "DIFFERS"
            ok = ok and s == o
        print("%-26s %18s %18s  %s" % (name, s, o, status))
    print()
    return ok


def report_times(exe, sbl_ms, omm_times):
    """Prints the time of one evaluation of the total energy, by the SBL and by OpenMM."""
    print("%-26s %18s  %s" % ("time of the total energy", "ms", "SBL / this (loading excluded, best of several runs)"))
    print("%-26s %18.3f" % ("SBL, " + os.path.basename(exe), sbl_ms))
    for label, ms in omm_times:
        print("%-26s %18.3f  %.2f" % (label, ms, sbl_ms / ms))
    print()


# Force fields
###############################################################################

# For each force field: its default file (found by sbl-pdb-fix-atomic-completeness.py), read by both codes,
# and the SBL program printing the energy of each term
FORCE_FIELDS = {
    "amber": {
        "ff": "amber",
        "exe": "sbl-energy-amber.exe",
    },
    "amber-ff19sb": {
        "ff": "amber-ff19sb",
        "exe": "sbl-energy-amber.exe",
    },
    "charmm": {
        "ff": "charmm",
        "exe": "sbl-energy-charmm.exe",
    },
}


def default_exe(name):
    build_dir = os.environ.get("SBL_BUILD_DIR", os.path.join(REPOSITORY_DIR, "build"))
    return os.path.join(build_dir, "Core", "Molecular_potential_energy", "src", "Molecular_potential_energy", name)


# main
###############################################################################

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("pdbs", nargs="+", help="Input PDB files")
    parser.add_argument("--ff", choices=sorted(FORCE_FIELDS), default="amber", help="Force field")
    parser.add_argument("--ff-file", help="Force field file read by the SBL (default: the package's file), and by OpenMM unless --openmm-ff-file")
    parser.add_argument("--openmm-ff-file", help="Force field file read by OpenMM, and used for the protonation (default: --ff-file)")
    parser.add_argument("--exe", help="SBL program printing the energy of each term (default: in $SBL_BUILD_DIR, else build/ of the repository)")
    parser.add_argument("--as-is", action="store_true", help="Use the PDB files as they are (already protonated, names of the force field)")
    parser.add_argument("--pH", type=float, default=7.0, help="pH of the protonation (default 7)")
    parser.add_argument("--out-dir", help="Directory of the prepared PDB files (default: a temporary directory)")
    parser.add_argument("--tol", type=float, default=1e-3, help="Tolerance per term, in kcal/mol (default 1e-3)")
    parser.add_argument("--timeout", type=float, default=600, help="Time limit of the SBL program, in seconds (default 600)")
    parser.add_argument("--time", action="store_true", help="Also time one evaluation of the total energy, by the SBL and by OpenMM")
    args = parser.parse_args()

    force_field = FORCE_FIELDS[args.ff]
    ff_file = os.path.abspath(args.ff_file) if args.ff_file else sbl_fix_pdb.force_field_file(force_field["ff"])
    openmm_ff_file = os.path.abspath(args.openmm_ff_file) if args.openmm_ff_file else ff_file
    exe = os.path.abspath(args.exe or default_exe(force_field["exe"]))
    if not os.path.isfile(exe):
        sys.exit("SBL program not found: %s (build the target %s, or give --exe)" % (exe, force_field["exe"]))

    out_dir = args.out_dir or tempfile.mkdtemp(prefix="sbl-compare-energies-")
    os.makedirs(out_dir, exist_ok=True)

    all_ok = True
    for fname_pdb in args.pdbs:
        fname = os.path.abspath(fname_pdb) if args.as_is else sbl_fix_pdb.prepare(fname_pdb, openmm_ff_file, args.pH, out_dir)
        if not args.as_is:
            print("prepared: %s" % fname)
        sbl = sbl_terms(exe, fname, ff_file, args.timeout, args.time)
        omm = openmm_terms(fname, openmm_ff_file)
        all_ok = report(fname, sbl, omm, args.tol) and all_ok
        if args.time:
            report_times(exe, sbl[2], openmm_times(fname, openmm_ff_file))

    sys.exit(0 if all_ok else 1)
