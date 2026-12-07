#!/usr/bin/env python3

"""Plots the minimizations of sbl-minimize-potential-energy: the energy and the RMS of the gradient along the evaluations.

  sbl-plot-minimization.py PREFIX-trace.txt [OTHER-trace.txt ...] [-o figure.png]

Each trace file (one line per evaluation: evaluation, energy, rms_gradient, best_energy) is a curve, labelled by
its name without -trace.txt: for instance the same protein minimized with several force fields. The energy
plotted is the lowest so far (the line search also evaluates conformations it rejects). Without -o, shows the
figure. Requires matplotlib.
"""

import argparse
import os

import matplotlib.pyplot as plt


def read_trace(fname):
    """The columns of a trace file: evaluations, energies, RMS gradients, best energies."""
    columns = ([], [], [], [])
    with open(fname) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            values = line.split()
            columns[0].append(int(values[0]))
            for k in range(1, 4):
                columns[k].append(float(values[k]))
    return columns


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("traces", nargs="+", help="PREFIX-trace.txt files written by sbl-minimize-potential-energy")
    parser.add_argument("-o", "--output", help="Image file of the figure (default: shows it)")
    args = parser.parse_args()

    fig, (ax_energy, ax_gradient) = plt.subplots(2, 1, sharex=True, figsize=(8, 7))
    for fname in args.traces:
        label = os.path.basename(fname).removesuffix(".txt").removesuffix("-trace")
        evaluations, _, rms_gradients, best_energies = read_trace(fname)
        ax_energy.plot(evaluations, best_energies, label=label)
        ax_gradient.plot(evaluations, rms_gradients, label=label, linewidth=0.8)

    ax_energy.set_ylabel("lowest energy so far (kcal/mol)")
    ax_energy.legend()
    ax_energy.grid(alpha=0.3)
    ax_gradient.set_yscale("log")
    ax_gradient.set_xlabel("evaluation of the energy")
    ax_gradient.set_ylabel("RMS of the gradient (kcal/mol/A)")
    ax_gradient.grid(alpha=0.3)
    fig.tight_layout()

    if args.output:
        fig.savefig(args.output, dpi=150)
        print("written", args.output)
    else:
        plt.show()


if __name__ == "__main__":
    main()
