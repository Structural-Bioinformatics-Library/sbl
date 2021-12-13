#! /usr/bin/env python3

# This script maps meta clusters obtained using the D-family matching algorithm from the SBL.
# A typical call looks as follows:
# sbl-map-meta-clusters.py -c original-clusters.txt -m meta-cluster-mapping.txt -o meta-cluster-output.txt

import os
from optparse import OptionParser
import sys

def read_mapping(meta_cluster_file):

    meta_cluster_mapping = dict()
    meta_clusters = open(meta_cluster_file)

    for line in meta_clusters:
        splitted = line.split()
        meta_cluster_mapping[splitted[0]] = splitted[1]

    return meta_cluster_mapping

parser = OptionParser()

parser.add_option("-c", "--clustering", dest="cluster_file", type="string", help="Input the file containing the clustering")
parser.add_option("-m", "--meta-clusters", dest="meta_cluster_file", type ="string", help="Input the file containing the meta cluster mapping")
parser.add_option("-o", "--output", dest="output_file", type ="string", help="Output file" )
(options, args) = parser.parse_args()

if not options.cluster_file:
    sys.exit("You must provide a valid clustering file.")
elif not options.meta_cluster_file:
    sys.exit("You must provide a valid meta cluster file.")
elif not options.output_file:
    sys.exit("You must provide an output file path.")
else:
    meta_cluster_mapping = read_mapping(options.meta_cluster_file)
    clusters = open(options.cluster_file)
    output = open(options.output_file, "w")
    for line in clusters:
        output.write("%s\n" % meta_cluster_mapping[line[:-1]])
