#!/usr/bin/env python3

import argparse

from SBL import SBL_Genetrank_gene_to_protein
from SBL_Genetrank_gene_to_protein import Genetrank_GeneProteinTranslator

parser = argparse.ArgumentParser(description='Script for translating between Gene names and Protein names making use of the gProfiles:convert API. Requires an internet connection.')
parser.add_argument('--input_file', '-f', dest='input_file', metavar='<FILE>', required=True, help='File containing the list of identifiers to be translated: for genes, format is UNIPROT_GN; for proteins, format is UNIPROTSWISSPROT')
parser.add_argument('--strip_variant', '-v', dest='ignore_variant', action='store_true', help='In case of protein names containing variant information (<PROTEIN_ID>-<VARIANT>) ignores the variant for translation purposes (variant may cause failure to translate or mistranslation).')

parser.add_argument('--direction', dest='direction', default='gene2protein', help='Translate direction: gene2protein (default), or protein2gene')

parser.add_argument('--output_file', '-o', dest='output_file', metavar='<FILE>', help='File into which to write the translated list. If none is provided the results will be printed to the terminal.')
parser.add_argument('--organism', '-s', dest='organism', required=True, help='Organism for which genes/proteins should be translated. A list of options for organism id can be found at https://biit.cs.ut.ee/gprofiler/page/organism-list')


args = parser.parse_args()

identifiers = []
with open(args.input_file) as input_file:
    for identifier in input_file:
        identifiers.append(identifier.strip('\n'))

translator = Genetrank_GeneProteinTranslator(args.organism, args.direction)
translations = translator.translate(identifiers, ignore_variant=args.ignore_variant)
print(translations)
translations.summary()

with open(args.output_file, 'w') as output_file:
    for translation in translations.get_successful()['Translations']:
        output_file.write('%s\n'%translation)
