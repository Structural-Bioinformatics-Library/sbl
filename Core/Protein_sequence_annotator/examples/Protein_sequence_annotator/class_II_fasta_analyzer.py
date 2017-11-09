#! /usr/bin/python

import re  #regular expressions
import string 
import sys #misc system
import os
from optparse import OptionParser
import SBL
from SBL import Sequence_annotators
from SBL import Sequence_filters
from Sequence_annotators import *
from Sequence_filters import *

name_line_re = re.compile(">([A-Za-z0-9\.]+)")
fasta_line_re = re.compile("^[A-Za-z]+")

parser = OptionParser()

# parse the results for a unique file
parser.add_option("-f", "--fasta", dest="fasta", type="string", help="Input the fasta file")

(options, args) = parser.parse_args()

if not options.fasta:
    sys.exit("You must provide a valid fasta file")
else:
    #read the fasta file
    fasta_sequences = []
    fasta_file = open(options.fasta)
    name = "No name"
    for line in fasta_file:
        name_line = name_line_re.search(line)
        fasta_line = fasta_line_re.search(line)

        if name_line:
            name = name_line.group(1)

        if fasta_line:
            fasta_sequences.append((name, line))
            name = "No name"

    fasta_file.close()

    #create annotator and filter
    phobius = Phobius_annotator()
    class_II = Class_II_filter()

    ann_seq_list = []
    #analyse each sequence contained in the file
    for name, fasta in fasta_sequences:
        ann_seq = Annotated_sequence(name, fasta)
        phobius.annotate(ann_seq)
        if class_II.filter(ann_seq):
            print "Probable class II candidate: %s" % (ann_seq.name)

