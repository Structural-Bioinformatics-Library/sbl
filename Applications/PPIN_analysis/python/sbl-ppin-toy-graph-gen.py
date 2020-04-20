from optparse import OptionParser


parser = OptionParser()

parser.add_option("-d", "--dir", dest="dir", metavar="FILE", help="Output directory")
parser.add_option("-n", dest="n", metavar="INT", default=35, help="Number of sources and targets")
parser.add_option("-m", dest="m", metavar="INT", default=35, help="Number of rows in the intermediary grid (should be >= n)")
parser.add_option("-p", dest="p", metavar="INT", default=1, help="Number of columns in the intermediary grid (should be >= 1)")


(options, args) = parser.parse_args()

n = options.n
m = options.m
p = options.p

toy_graph_path = options.dir + '/toy_graph.in'
toy_sources_path = options.dir + '/toy_sources.in'
toy_targets_path = options.dir + '/toy_targets.in'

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
