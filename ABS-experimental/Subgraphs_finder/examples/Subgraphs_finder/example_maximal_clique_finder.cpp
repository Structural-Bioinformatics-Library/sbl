/*
 * Max_Clique.cpp
 *
 *  Created on: 14 Jan 2014
 *      Author: nmaloddo
 */


#include <boost/config.hpp>
#include <boost/graph/graph_traits.hpp>
#include <boost/graph/adjacency_list.hpp>
#include <boost/property_map/property_map.hpp>

#include <iostream>
#include <vector>

#include "Max_Clique.h"

using namespace boost;

typedef adjacency_list<vecS, vecS, undirectedS> Graph_T;
typedef graph_traits < Graph_T >::vertex_descriptor Node_T;

/*
 * This create the following graph, and test max clique on it
 *
 *  (0)       (1)
 *     \     / | \
 *      \   /  |  \
 *       (2)---|---(3)
 *      /   \  |  /
 *     /     \ | /
 *  (4)-------(5)
 *
 *  -> Maximum clique should be {1,2,3,5}
 */


int main(){

	Graph_T my_graph;
	std::vector<Node_T> nodes;

	//adding nodes
	for(size_t i(0); i<6;++i){
		nodes.push_back( add_vertex(my_graph) );
	}

	//adding edges
	add_edge(nodes[0], nodes[2], my_graph);
	add_edge(nodes[1], nodes[2], my_graph);
	add_edge(nodes[1], nodes[3], my_graph);
	add_edge(nodes[1], nodes[5], my_graph);
	add_edge(nodes[2], nodes[3], my_graph);
	add_edge(nodes[2], nodes[4], my_graph);
	add_edge(nodes[2], nodes[5], my_graph);
	add_edge(nodes[3], nodes[5], my_graph);
	add_edge(nodes[4], nodes[5], my_graph);

	std::cout << std::endl;
	std::cout << "  (0)       (1)\n";
	std::cout << "     \\     / | \\ \n";
	std::cout << "      \\   /  |  \\ \n";
	std::cout << "       (2)---|---(3)\n";
	std::cout << "      /   \\  |  / \n";
	std::cout << "     /     \\ | / \n";
	std::cout << "  (4)-------(5)\n";
	std::cout << std::endl;

	Max_Clique<Graph_T> solver(my_graph);
	solver.max_clique();

	std::vector<Node_T> maximum_clique( solver.get_best_clique() );
	std::cout <<  "Maximum clique has " << maximum_clique.size() << " nodes: {";
	for(size_t i(0); i< maximum_clique.size() -1; i++){
		std::cout << maximum_clique[i] << ",";
	}
	std::cout << maximum_clique[ maximum_clique.size()-1 ] << "}\n";
}

