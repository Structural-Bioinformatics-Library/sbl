#!/usr/bin/env python3

from SBL.Samples_2_generator import *
from optparse import OptionParser


parser = OptionParser()
Samples_2_generator.add_program_options(parser)
parser.add_option("-o", dest="output_prefix", type="string", default="data", help="Prefix for the files containing the generated data")
(options, args) = parser.parse_args()

generator = Samples_2_generator()
generator.run(options.output_prefix)
