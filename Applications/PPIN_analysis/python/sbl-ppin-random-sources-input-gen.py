import random
import argparse

parser = argparse.ArgumentParser(description='Randomly select a given number of sources from a given set of sources.')

parser.add_argument('-s', '--sources', metavar='FILE', help='The file with the complete set of sources.')
parser.add_argument('-o', '--output', metavar='FILE', help='The output file to which the new set should be saved.')
parser.add_argument('-n', '--n-sources', metavar='INT', type=int, help='The size of the resulting subset.')

args = parser.parse_args()

sources = None
with open(args.sources) as full_sources:
    sources = [source for source in full_sources]

random.shuffle(sources)

with open(args.output, 'w') as out_file:
    for source in sources[:args.n_sources]:
        print(source)
        out_file.write(source)
