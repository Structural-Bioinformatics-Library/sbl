#!/usr/bin/python

from Samples_2_generator import *
from optparse import OptionParser

generator = Samples_2_generator()

parser = OptionParser()

generator.get_options(parser)
parser.add_option("-o", dest="output_prefix", type="string", default="data", help="Prefix for the files containing the generated data")

(options, args) = parser.parse_args()

generator.set_options(options)
generator.run(options.output_prefix)
