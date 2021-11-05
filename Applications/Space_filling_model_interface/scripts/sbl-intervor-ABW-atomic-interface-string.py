#!/usr/bin/env python3

from optparse import OptionParser
from SBL import Space_filling_model_interface as sfmi


#options
#i################################################################################
parser = OptionParser()
parser.add_option("-f", "--pdb-file", dest="ifname_pdb", metavar="FILE", help="PDB for complex")
parser.add_option("-p", "--partner-A", dest="partner_A_chains", help="Intervor: chain spec for partner A")
parser.add_option("-q", "--partner-B", dest="partner_B_chains", help="Intervor: chain spec for partner B")
parser.add_option("-v", "--verbose", action="store", type="int", default=0, dest="verbose", help="Dump high level statistics : \n 0 (default) : no output get printed \n 1 (run level) : the program prints intermediate statistics on the task performed. \n 2 (final statistics) : the program prints the final statistics. \n 3 (all) : run level + final statistics.")

parser.add_option("-d", "--dir-xml", dest="dir_xml", default=".", help="Directory containing the xml interface file")
parser.add_option("-m", "--mode", dest="abw_mode", default="ABW",  help="Spec of interface to process: AB, AW-BW, ABW")

parser.add_option("-o", "--odir", dest="output_directory", default=".", help="Output directory")

(options, args) = parser.parse_args()

proj = sfmi.Intervor_interface_signature_dumper(options.ifname_pdb, options.dir_xml, options.partner_A_chains, options.partner_B_chains, options.abw_mode, options.verbose, options.output_directory)
proj.run()
