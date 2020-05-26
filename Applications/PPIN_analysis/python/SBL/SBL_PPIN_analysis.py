import math
import numpy as np
import matplotlib.pyplot as plt

class PPIN_analysis:
    def __init__(self, ppi_graph_file_name):
        self.ppi_protein_labels, self.ppi_graph = self.load_ppi(ppi_graph_file_name)

    def load_ppi(self, ppi_graph_file_name):
        proteins = set()
        edges = set()

        # Get proteins and edges
        with open(ppi_graph_file_name) as ppi_graph_file:
            for line in ppi_graph_file:
                line = line.split()
                proteins.update(line)
                edges.add((line[0], line[1]))

        # Transform edges in adjacenty graph
        proteins = list(proteins)
        graph = [[0 for _ in proteins] for _ in proteins]
        for edge in edges:
            graph[proteins.index(edge[0])][proteins.index(edge[1])] = 1
            graph[proteins.index(edge[1])][proteins.index(edge[0])] = 1

        return np.array(proteins), np.array(graph)

    def get_node_degrees(self):
        return [sum(protein_row) for protein_row in self.ppi_graph]

    def plot_degree_distribution(self, show=False, figure_format='pdf', logscale=False):
        plt.title('Degree distribution for PPIN')
        if not logscale:
            plt.hist(self.get_node_degrees())
        else:
            plt.hist([math.log(degree) for degree in self.get_node_degrees()])
            plt.xlabel('x in log scale')
        if show:
            plt.show()
        else:
            plt.savefig('degree_distribution_for_ppin.' + figure_format)
        plt.clf()

