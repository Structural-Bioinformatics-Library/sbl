#!/usr/bin/env python3

"""Writes copies of a PDB structure on a grid, one chain per copy, for benchmark_molecular_potential_energy.

  benchmark_make_copies.py structure.pdb copies.pdb [--copies 62] [--spacing 20]

The copies are translated by multiples of --spacing angstroms on a 4 x 4 x n grid: with ala5.pdb
(53 atoms) and the defaults, 3 286 atoms, 5.4 million pairs, no overlap. Each chain ends with a full
TER record (serial number, residue): a bare TER makes the conformation loader lose atoms.
"""

import argparse

CHAINS = 'ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789'


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('structure')
    parser.add_argument('output')
    parser.add_argument('--copies', type=int, default=62, help='number of copies, at most %d (one chain each)' % len(CHAINS))
    parser.add_argument('--spacing', type=float, default=20.0, help='distance between two copies, in angstroms')
    args = parser.parse_args()
    if args.copies > len(CHAINS):
        parser.error('at most %d copies' % len(CHAINS))

    atoms = [line for line in open(args.structure) if line.startswith(('ATOM', 'HETATM'))]
    with open(args.output, 'w') as out:
        serial = 1
        for c in range(args.copies):
            dx, dy, dz = (args.spacing * k for k in (c % 4, (c // 4) % 4, c // 16))
            for line in atoms:
                x, y, z = float(line[30:38]) + dx, float(line[38:46]) + dy, float(line[46:54]) + dz
                out.write('%s%5d%s%s%s%8.3f%8.3f%8.3f%s' % (line[:6], serial, line[11:21], CHAINS[c], line[22:30], x, y, z, line[54:]))
                serial += 1
            last = atoms[-1]
            out.write('TER   %5d      %s %s%s\n' % (serial, last[17:20], CHAINS[c], last[22:26]))
            serial += 1
        out.write('END\n')
    print('%s: %d copies, %d atoms' % (args.output, args.copies, args.copies * len(atoms)))


if __name__ == '__main__':
    main()
