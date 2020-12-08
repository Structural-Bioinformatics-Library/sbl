import os
import math
import numpy as np
import matplotlib.pyplot as plt

#\sbl_add_package_main_class{PPIN_analysis,SBL::SBL_PPIN_network_statistical_analysis::PPIN_network_statistical_analysis,
##                           A class that gives an interface for performing some statistical analysis on a PPIN,
##                           A class that gives an interface for performing some statistical analysis on a PPIN specified throgh a file path.
##}
class PPIN_network_statistical_analysis:

    ## \name Constructions
    ## @{

    ## Default constructor
    def __init__(self, ppi_graph_file_name):
        self.ppi_graph_file_name = ppi_graph_file_name

        # Get proteins and edges
        self.proteins = set()
        self.edges = set()
        with open(ppi_graph_file_name) as ppi_graph_file:
            for line in ppi_graph_file:
                line = line.split()
                self.proteins.update(line[:2])
                edge = (line[0], line[1], line[2].strip('\n'))
                if (edge[1], edge[0], edge[2]) not in self.edges:
                    self.edges.add(edge)

        # Create adjacency matrix
        self.proteins = list(self.proteins)
        self.adjacency_matrix = np.zeros((len(self.proteins), len(self.proteins))) #[[0 for _ in self.proteins] for _ in self.proteins]
        for edge in self.edges:
            self.adjacency_matrix[self.proteins.index(edge[0])][self.proteins.index(edge[1])] = 1
            self.adjacency_matrix[self.proteins.index(edge[1])][self.proteins.index(edge[0])] = 1

    ## @}
    ## \name Statistics
    ## @{

    ## Generates the reachability matrix for the PPIN
    def get_reachability_matrix(self):
        colors = list(range(len(self.proteins)))

        changes = None
        while changes != 0:
            changes = 0
            for i in range(len(colors)):
                for j in range(len(colors)):
                    if self.adjacency_matrix[i][j] == 1:
                        colors[i] = min(colors[i], colors[j])
                        colors[j] = min(colors[i], colors[j])
                        changes += 1

        print(set(colors))

    ## Gets a list with the node degrees
    def get_node_degrees(self):
        return [sum(protein_row) for protein_row in self.adjacency_matrix]

    ## @}
    ## \name Visualizations
    ## @{

    ## Plots a histogram of the degrees of the nodes on the network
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

    ## @}
    ## \name Other
    ## @{

    ## Prints a summary of the network: number of nodes, of edges (and arcs), and number of self-interactions
    def summary(self):
        print('# Nodes:', len(self.proteins))
        print('# Edges:', len(self.edges)*2, '(%d Arcs)' % len(self.edges))
        print('\tOf which %d Self-Interactions' % len([edge for edge in self.edges if edge[0] == edge[1]]))

    ## @}
