from __future__ import print_function

import os
import random
import argparse

parser = argparse.ArgumentParser(description='Randomly select a given number of sources from a given set of sources.')

parser.add_argument('-s', '--sources', dest='sources_file_name', metavar='FILE', help='The file with the complete set of sources.')
parser.add_argument('-o', '--output', dest='output_file_name', metavar='FILE', help='The output file to which the new set should be saved.')
parser.add_argument('-n', '--n-sources', dest='n_sources', metavar='INT', type=int, help='The size of the resulting subset.')
parser.add_argument('-N', '--n-subsets', dest='n_subsets', metavar='INT', type=int, default=1, help='The number of subset files to be generated.')
parser.add_argument('-d', '--output-dir', dest='output_dir_name', metavar='DIR', default='./', help='The output directory for the N files that will be generated if using the multiple subsets argument. In this case the output file name will be suffixed with -<X>, where X is the number of the subset')
parser.add_argument('-v', '--verbose', dest='verbose', action='store_true', help='Flag informing the program to print the contents of each generated subset to the console.')

args = parser.parse_args()

def get_sources(input_file):
    sources = None
    with open(input_file) as full_sources:
        sources = [source for source in full_sources]

    return sources

def write_random_sources_to_file(output_file, sources, verbose):
    if verbose:
        print('=start=')
    with open(output_file, 'w') as out_file:
        for source in sources:
            if verbose: print(source, end='')
            out_file.write(source)
    if verbose:
        print('==end==')

def generate_random_sources_file(sources, output_file, n, verbose=False):
    random.shuffle(sources)
    write_random_sources_to_file(output_file, sources[:n], verbose=verbose)


def generate_multiple_subsets(input_file, output_file_base, output_directory, n, N, verbose=False):
    sources = get_sources(input_file)

    output_file_base = os.path.splitext(output_file_base)

    for x in range(0, N):
        generate_random_sources_file(sources, output_directory + '/' + output_file_base[0] + '-%d' % x + output_file_base[1], n, verbose=verbose)

generate_multiple_subsets(args.sources_file_name, args.output_file_name, args.output_dir_name, args.n_sources, args.n_subsets, verbose=args.verbose)
