#! /usr/bin/python
#Building hybrid HMMs from the motifs returned by the Rigid blocks algo

from optparse import OptionParser
from Rigid_blocks_sequence_analyzer import *

parser = OptionParser()

# fetch the results in the given directory
parser.add_option("-r", "--results", dest="res_directory", type="string", help="Input the directory containing the rigid blocks results, must also contain a spec_file directory")
parser.add_option("-f", "--fasta", dest="fasta_file", type="string", help="Input a file containing the fasta sequences of all the structures which will be analyzed")
parser.add_option("-d", "--domain", dest="domain", type="string", help="Input the domain you which to scan (D1, D2, D3, ALL)")
parser.add_option("-t", "--threshold", dest="threshold", type="float", help="Input the threshold to start the analysis from.")
parser.add_option("-o", "--output", dest="output_directory", type="string", help="Input the directory to output the HMM files. (Optional)")

(options, args) = parser.parse_args()

if (not options.res_directory):
    sys.exit("You must provide a valid results directory.")
elif (not options.threshold):
    sys.exit("You must provide a valid threshold.")
elif(not options.fasta_file):
    sys.exit("You must provide a fasta file.")
elif(not options.output_directory):
    seq_ana = Sequence_analyzer(options.res_directory, options.fasta_file)
    if(options.domain):
        seq_ana.run(options.threshold, options.domain)
    else:
        seq_ana.run(options.threshold)
else:
    seq_ana = Sequence_analyzer(options.res_directory, options.fasta_file, options.output_directory)
    if(options.domain):
        seq_ana.run(options.threshold, options.domain)
    else:
        seq_ana.run(options.threshold)
