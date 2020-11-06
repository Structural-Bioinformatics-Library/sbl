#!/usr/bin/python

import pdb
import argparse
import sys
import os
import re

from graphviz import Digraph
from graphviz import Graph

# https://pypi.org/project/graphviz/
# https://graphviz.readthedocs.io/en/stable/



# Plotting bipartite graphs Sources - targets
#i################################################################################

class Bipartite_graph_plotter:

    def __init__(self, options):
        self.options = options
        self.edges_list = []

        if os.path.isfile(self.options.ifn_edges):
            lines = open(self.options.ifn_edges, "r").readlines()
            for line in lines:
                self.edges_list.append(  self.get_nodes_labels(line) )
            #sys.exit(self.edges_list)
        msg = "Num. edges loaded:%s" % len(self.edges_list)
        print(msg)

    def get_nodes_labels(self, line):
        aux = re.split('\s+', line.rstrip())
        if len(aux)==2:
            return (aux[0], aux[1])
        else:
            if len(aux)!=4:
                print(line)
                sys.exit("One line: 4 labels ie P+G for each edge")

            if self.options.labels_mode == "P":
                return (aux[0], aux[2])
            elif self.options.labels_mode == "G":
                return (aux[1], aux[3])
            elif self.options.labels_mode == "PG":
                l = "%s/%s" % (aux[0], aux[1]) # protein/gene for left node
                r = "%s/%s" % (aux[2], aux[3]) # protein/gene for right node
                return (l,r)


    def test(self):
        dot = Digraph(comment='The Round Table')

        dot.node('A', 'King Arthur')
        dot.node('B', 'Sir Bedevere the Wise')
        dot.node('L', 'Sir Lancelot the Brave')

        dot.edges(['AB', 'AL'])
        dot.edge('B', 'L', constraint='false')

        print(dot.source)

    # https://www.programcreek.com/python/example/104475/graphviz.Graph
    def dump_dot_bipartite(self) -> Graph:  # pragma: no cover
            """Returns a :class:`graphviz.Graph` representation of this bipartite graph."""
            if Graph is None:
                raise ImportError('The graphviz package is required to draw the graph.')

            graph = Graph()
            graph.attr(rankdir='LR')
            nodes_left = {}  # type: Dict[TLeft, str]
            nodes_right = {}  # type: Dict[TRight, str]
            node_id = 0

            # for (left, right), value in self.bipartite._edges.items():
            for pair in self.edges_list:
                left = pair[0]; right = pair[1]
                #print(left, right)
                if left not in nodes_left:
                    name = 'node{:d}'.format(node_id)
                    nodes_left[left] = name

                    # label = str(self.subjects_by_id[left])
                    label = "S-%s" % left

                    graph.node(name, label=label)
                    node_id += 1
                if right not in nodes_right:
                    name = 'node{:d}'.format(node_id)
                    nodes_right[right] = name

                    # label = str(self.automaton.patterns[right][0])
                    label = "T-%s" % right

                    graph.node(name, label=label)
                    node_id += 1
                # edge_label = value is not True and str(value) or ''
                edge_label = "" # "%s-%s" % (left, right)
                graph.edge(nodes_left[left], nodes_right[right], edge_label)

            ofname_dot = re.sub(".txt", ".dot", self.options.ifn_edges)

            ofp = open(ofname_dot, "w")
            g = graph.source + "\n"
            ofp.write(g)
            ofp.close()

            ofname_dot_pdf = re.sub(".txt", "-dot.pdf", self.options.ifn_edges)
            cmd = "dot -Tpdf %s -o %s" % (ofname_dot,  ofname_dot_pdf)
            os.system(cmd)
            print( ("okular %s" % ofname_dot_pdf) )

            ofname_circo_pdf = re.sub(".txt", "-circo.pdf", self.options.ifn_edges)
            cmd = "circo -Tpdf %s -o %s" % (ofname_dot,  ofname_circo_pdf)
            os.system(cmd)
            print( ("okular %s" % ofname_circo_pdf) )



# Plotting bipartite graphs Sources - targets
#i################################################################################


parser = argparse.ArgumentParser(description='My parser')
parser.add_argument("-f", "--fname", type=str, dest="ifn_edges", help="Filename containing the edges")
parser.add_argument("-m", "--labels-mode", type=str, dest="labels_mode", default="G", help="Labels for nodes: P(prot) G(genes) PG(the two)")
options = parser.parse_args()
graphp  = Bipartite_graph_plotter(options)
graphp.dump_dot_bipartite()
