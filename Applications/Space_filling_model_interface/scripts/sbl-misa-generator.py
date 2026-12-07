#!/usr/bin/env python3

import argparse

from SBL import Space_filling_model_interface as sfmi


#options
#i################################################################################
#parser = OptionParser()
parser = argparse.ArgumentParser(
    description="Generate MISA interface residue strings from Intervor XML output.",
    formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    allow_abbrev=False,
)

parser.add_argument("-f", "--pdb-file", "--filename", dest="ifname_pdb", help="PDB for complex")
parser.add_argument("-P", "--partners", action="append", dest="partners_chains", default=[], help="Intervor: chain spec for one partner; use twice, e.g. -P A -P B")
parser.add_argument("-v", "--verbose", action="store", type=int, default=0, dest="verbose", help="Dump high level statistics : \n 0 (default) : no output get printed \n 1 (run level) : the program prints intermediate statistics on the task performed. \n 2 (final statistics) : the program prints the final statistics. \n 3 (all) : run level + final statistics.")

parser.add_argument("-d", "--dir-xml", "--directory-output", dest="dir_xml", default=".", help="Directory containing the xml interface file")
parser.add_argument("-m", "--mode", dest="abw_mode", default="ABW",  help="Spec of interface to process: AB, AW-BW, ABW")

parser.add_argument("-o", "--odir", dest="output_directory", default=".", help="Output directory")

options = parser.parse_args()

if len(options.partners_chains) != 2:
    parser.error("expected exactly two -P/--partners options")
partner_A_chains = options.partners_chains[0]
partner_B_chains = options.partners_chains[1]

proj = sfmi.Intervor_interface_signature_dumper(options.ifname_pdb, options.dir_xml, partner_A_chains, partner_B_chains, options.abw_mode, options.verbose, options.output_directory)
proj.run()
