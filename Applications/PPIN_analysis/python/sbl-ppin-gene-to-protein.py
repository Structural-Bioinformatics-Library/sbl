#!/usr/bin/python

import argparse

from SBL import SBL_PPIN_gene_to_protein
from SBL_PPIN_gene_to_protein import GeneProteinTranslator

parser = argparse.ArgumentParser(description='Script for translating between Gene names and Protein names making use of the gProfiles:convert API. Requires an internet connection.')
parser.add_argument('--input_file', '-f', dest='input_file', metavar='<FILE>', required=True, help='File from which to get the list of identifiers to be translated.')
parser.add_argument('--output_file', '-o', dest='output_file', metavar='<FILE>', help='File into which to write the translated list. If none is provided the results will be printed to the terminal.')
parser.add_argument('--organism', '-s', dest='organism', required=True, help='Organism for which genes/proteins should be translated.')
parser.add_argument('--protein_to_gene', '-p2g', dest='protein_to_gene', action='store_true', help='Translate from protein names to gene names.')

args = parser.parse_args()

identifiers = []
with open(args.input_file) as input_file:
    for identifier in input_file:
        identifiers.append(identifier.strip('\n'))

translator = GeneProteinTranslator(args.organism, args.protein_to_gene)
translations = translator.translate(identifiers)

failed_translations = 0
for source_identifier in translations:
    print(source_identifier, '\t\t', translations[source_identifier])
    if translations[source_identifier] == 'None':
        failed_translations += 1

print()
print("Of %d identifiers %d weren't translated (API call returned 'None')" % (len(identifiers), failed_translations))
