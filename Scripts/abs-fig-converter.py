#!/usr/bin/python

import re  #regular expressions 
import sys #misc system
import os
from optparse import OptionParser
import pdb


class ABS_fig_converter:

    def __init__(self, options):

        self.fig_directory = options.fig_directory

        self.re_pdf_file   = re.compile("(.*)\.pdf$")

#i################################################################################
#i################################################################################

    def convert_pdf(self):        
        for f in os.listdir(self.fig_directory):
            if os.path.isfile("%s/%s" %(self.fig_directory, f)):
                rem_pdf_file = self.re_pdf_file.match(f)
                if rem_pdf_file:
                    os.system("convert -antialias %s/%s.pdf %s/%s.jpg" % (self.fig_directory, rem_pdf_file.group(1), self.fig_directory, rem_pdf_file.group(1)))
        
#i################################################################################

    def run(self):

        self.convert_pdf()

#i################################################################################



# main
#i################################################################################

parser = OptionParser()
parser.add_option("-d", dest="fig_directory", type="string", default="fig", help="directory containing the pdf figures")

(options, args) = parser.parse_args()

manager = ABS_fig_converter(options)
manager.run()
