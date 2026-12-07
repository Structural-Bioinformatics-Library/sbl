#!/usr/bin/env python3

"""Prepares a protein for the energy programs of the SBL: completes it and adds the hydrogens of a force field.

For each input PDB file, writes OUT_DIR/<name>-fixed.pdb:
  - only the chains given by --chains are kept (default: all the chains);
  - PDBFixer removes the heterogens and the water, replaces the nonstandard residues, and adds the
    missing residues of the internal gaps (not the unresolved ends) and the missing heavy atoms;
  - OpenMM's Modeller removes the hydrogens and adds those of the force field templates, at the given pH
    (PDBFixer.addMissingHydrogens leaves strained O-H bonds);
  - SSBOND records are added for the disulfide bonds: OpenMM only writes CONECT records, and the SBL
    loader only reads SSBOND ones.

  sbl-pdb-fix-atomic-completeness.py protein.pdb [other.pdb ...] [--chains A B ...] [--ff amber|amber-ff19sb|charmm] [--ff-file FILE] [--pH 7.0] [--out-dir DIR]

The hydrogens, and their names, are those of the force field: prepare the file with the force field of
the energy (--ff charmm for sbl-energy-charmm). The force field files are those of the package
Molecular_potential_energy, found in $SBL_DIR/Core/Molecular_potential_energy/data/force-fields (or, without $SBL_DIR,
in the source tree containing this script); --ff-file gives another file. Requires OpenMM and PDBFixer.
"""

import argparse
import os
import random

import openmm
from openmm import app, unit

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))

# The force field files, in the directory data/force-fields of the package Molecular_potential_energy
FF_NAMES = {
    "amber": "amber-ff14sb.xml",
    "amber-ff19sb": "amber-ff19sb.xml",
    "charmm": "charmm36.xml",
}


def force_field_file(ff):
    """The file of the force field ff, in Core/Molecular_potential_energy/data/force-fields: that of $SBL_DIR, or of the
    source tree containing this script (installed, the script is in $SBL_DIR_INSTALL/bin, without the data)."""
    roots = []
    if os.environ.get("SBL_DIR"):
        roots.append(os.environ["SBL_DIR"])
    roots.append(os.path.join(SCRIPT_DIR, "..", "..", ".."))  # Applications/PDB_utilities/scripts
    candidates = [os.path.join(root, "Core", "Molecular_potential_energy", "data", "force-fields", FF_NAMES[ff]) for root in roots]
    for fname in candidates:
        if os.path.isfile(fname):
            return os.path.abspath(fname)
    raise SystemExit("Force field file %s not found (looked for %s): set $SBL_DIR or give --ff-file"
                     % (FF_NAMES[ff], ", ".join(os.path.normpath(c) for c in candidates)))


def prepare(fname_pdb, ff_file, pH, out_dir, chains=None):
    """Writes the protein of fname_pdb, completed and with the hydrogens of the force field ff_file (read
    by OpenMM), in out_dir; only the chains of identifiers chains are kept (None: all the chains). Returns
    the name of the written file."""
    from pdbfixer import PDBFixer

    random.seed(0)   # Modeller and PDBFixer draw the initial positions of the added atoms with random
    fixer = PDBFixer(filename=fname_pdb)
    if chains:
        ids = [c.id for c in fixer.topology.chains()]
        unknown = sorted(set(chains) - set(ids))
        if unknown:
            raise SystemExit("%s: no chain %s (chains: %s)" % (fname_pdb, ", ".join(unknown), " ".join(dict.fromkeys(ids))))
        fixer.removeChains(chainIds=[i for i in ids if i not in chains])
    fixer.removeHeterogens(keepWater=False)
    fixer.findMissingResidues()
    kept_chains = list(fixer.topology.chains())
    # only the internal gaps, not the unresolved ends
    fixer.missingResidues = {k: v for k, v in fixer.missingResidues.items()
                             if 0 < k[1] < len(list(kept_chains[k[0]].residues()))}
    fixer.findNonstandardResidues()
    fixer.replaceNonstandardResidues()
    fixer.findMissingAtoms()
    fixer.addMissingAtoms(seed=0)

    # The hydrogens of the force field templates (PDBFixer.addMissingHydrogens leaves strained O-H bonds)
    modeller = app.Modeller(fixer.topology, fixer.positions)
    modeller.delete([a for a in modeller.topology.atoms() if a.element == app.element.hydrogen])
    modeller.addHydrogens(app.ForceField(ff_file), pH=pH, platform=openmm.Platform.getPlatformByName("Reference"))

    stem = os.path.splitext(os.path.basename(fname_pdb))[0]
    fname_out = os.path.join(out_dir, stem + "-fixed.pdb")
    with open(fname_out, "w") as f:
        app.PDBFile.writeFile(modeller.topology, modeller.positions, f, keepIds=True)
    add_ssbond_records(fname_out, modeller.topology, modeller.positions)
    return fname_out


def add_ssbond_records(fname_pdb, topology, positions):
    """Adds the SSBOND records of the disulfide bonds of topology: OpenMM only writes CONECT records,
    the SBL loader only reads SSBOND ones."""
    records = []
    for a, b in topology.bonds():
        if a.name == "SG" and b.name == "SG":
            length = unit.norm(positions[a.index] - positions[b.index]).value_in_unit(unit.angstrom)
            ra, rb = sorted((a.residue, b.residue), key=lambda r: r.index)
            records.append("SSBOND %3d CYS %1s %4s%1s   CYS %1s %4s%1s%s  1555   1555 %5.2f\n"
                           % (len(records) + 1, ra.chain.id, ra.id, ra.insertionCode or " ",
                              rb.chain.id, rb.id, rb.insertionCode or " ", " " * 23, length))
    if not records:
        return
    with open(fname_pdb) as f:
        lines = f.readlines()
    # SSBOND comes before CRYST1 and the coordinates (the order of the PDB format, required by libcifpp)
    first = next(i for i, line in enumerate(lines) if line.startswith(("CRYST1", "ATOM", "HETATM", "MODEL")))
    with open(fname_pdb, "w") as f:
        f.writelines(lines[:first] + records + lines[first:])


# main
###############################################################################

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("pdbs", nargs="+", help="Input PDB files")
    parser.add_argument("--chains", nargs="+", metavar="ID", help="Identifiers of the chains kept (default: all the chains)")
    parser.add_argument("--ff", choices=sorted(FF_NAMES), default="amber", help="Force field whose hydrogens are added (default amber)")
    parser.add_argument("--ff-file", help="Force field file read by OpenMM (default: the package's file of --ff)")
    parser.add_argument("--pH", type=float, default=7.0, help="pH of the protonation (default 7)")
    parser.add_argument("--out-dir", default=".", help="Directory of the prepared PDB files (default: the current directory)")
    args = parser.parse_args()

    ff_file = os.path.abspath(args.ff_file) if args.ff_file else force_field_file(args.ff)
    os.makedirs(args.out_dir, exist_ok=True)
    for fname_pdb in args.pdbs:
        print(prepare(fname_pdb, ff_file, args.pH, args.out_dir, args.chains))
