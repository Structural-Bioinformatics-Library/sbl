import argparse
from argparse import ArgumentParser


parser = ArgumentParser(
        formatter_class=argparse.RawDescriptionHelpFormatter,
        description='Create a toy graph as described in [add reference to the definition here] parametrized by n, m, and p.\nThe output are three files that are added to the given directory:\n\t1. toy_graph.in contains the graph as a list of edges\n\t\t(each line is of the form `node_name\\tnode_name\\n`).\n\t2. toy_sources.in contains the names of the sources, one per line.\n\t3. toy_targets.in contains the names of the targets, also one per line.'
        )

parser.add_argument("-d", "--dir", dest="dir", metavar="FILE", help="Output directory")
parser.add_argument("-n", dest="n", metavar="INT", type=int, default=35, help="Number of sources and targets")
parser.add_argument("-m", dest="m", metavar="INT", type=int, default=35, help="Number of rows in the intermediary grid (should be >= n)")
parser.add_argument("-p", dest="p", metavar="INT", type=int, default=1, help="Number of columns in the intermediary grid (should be >= 1)")


args = parser.parse_args()

n = args.n
m = args.m
p = args.p

toy_graph_path = args.dir + '/toy_graph.in'
toy_sources_path = args.dir + '/toy_sources.in'
toy_targets_path = args.dir + '/toy_targets.in'

sources = ['s_' + str(i) for i in range(n)]
targets = ['t_' + str(i) for i in range(n)]
middle = [['m_' + str(j) + '_' + str(i) for i in range(p)] for j in range(m)]

with open(toy_sources_path, 'w') as toy_sources_file:
    for source in sources:
        toy_sources_file.write(source + '\n')

with open(toy_targets_path, 'w') as toy_targets_file:
    for target in targets:
        toy_targets_file.write(target + '\n')

with open(toy_graph_path, 'w') as toy_graph_file:
    # Connect sources
    for i, source in enumerate(sources):
        for middle_row in middle[:i + 1]:
            toy_graph_file.write(source + '\t' + middle_row[0] + '\n')
            print(source, middle_row[0])

    # Connect middle
    for i, middle_row in enumerate(middle[:-1]):
        for j in range(p-1):
            toy_graph_file.write(middle_row[j] + '\t' + middle_row[j+1] + '\n')
            toy_graph_file.write(middle_row[j] + '\t' + middle[i+1][j] + '\n')
            print(middle_row[j], middle_row[j+1])
            print(middle_row[j], middle[i+1][j])

    for j in range(p-1):
        toy_graph_file.write(middle[-1][j] + '\t' + middle[-1][j+1] + '\n')
        print(middle[-1][j], middle[-1][j+1])

    # Connect targets
    for i, target in enumerate(targets):
        for middle_row in middle[:i + 1]:
            toy_graph_file.write(target + '\t' + middle_row[-1] + '\n')
            print(target, middle_row[-1])
