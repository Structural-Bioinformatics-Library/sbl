/*
 * Max_Clique.h
 *
 *  Created on: 14 Jan 2014
 *      Author: nmaloddo
 */

#ifndef MAX_CLIQUE_H_
#define MAX_CLIQUE_H_

#include <set>
#include <vector>
#include <map>
#include <algorithm>
#include <boost/graph/graph_traits.hpp>
#include <boost/graph/sequential_vertex_coloring.hpp>
#include <boost/property_map/property_map.hpp>
//requirements are: undirected boost adjacency_list with vecS for
//edges It compiles with bidirectional and directed, but the colour
//map computation from boost is based on adjacency and will not
//compute correctly the colours if edges are oriented and not doubled.

/**
 * Template class that, given a boost graph, will find a maximum cardinality clique using P.R.J Ostergard algorithm.
 * - Node colours are approximated using sequential node colouring
 * - Time limit is not implemented
 */


/**
 * Maximum Clique Solver algorithm
 * It is inspired from "A fast algorithm for the maximum clique problem", P. R. J. Östergård, Discrete Applied Mathematics 120 (2002), 197-207.
 * The only difference is that here the number of colours in the neighbourhood of a node is crudely approximated
 */
template <class Graph_T> class Max_Clique {
private:
	/** Retrieving types from the graph class */
  typedef typename boost::graph_traits<Graph_T>::vertex_descriptor Node_T;
  typedef typename boost::graph_traits<Graph_T>::vertices_size_type Node_Size_T;
  typedef typename boost::property_map<Graph_T, boost::vertex_index_t>::type Node_Index_Map_T;
  typedef typename boost::graph_traits<Graph_T>::vertex_iterator Node_Iterator_T;
  typedef typename boost::graph_traits<Graph_T>::adjacency_iterator Adj_Iterator_T;
  typedef typename boost::graph_traits<Graph_T>::out_edge_iterator Out_Iterator_T;
  typedef typename boost::graph_traits<Graph_T>::in_edge_iterator In_Iterator_T;
  typedef typename boost::property_map<Graph_T, boost::vertex_index_t>::const_type vertex_index_map;

	/** the successors of a node, in increasing order **/
	std::vector< std::set<std::size_t> > successors;

	/** reference to the original graph */
	Graph_T & my_graph;

	/** number of node in the graph */
	size_t nb_node;

	/** the list of nodes, in increasing order of their number of neighbours colour */
	std::vector<Node_T> ordered_node_list;

	/** the node set (nodes are represented by node_ids that are their position in ordered_node_list) */
	std::set<std::size_t> full_set;

	/** the number of colour in the neighbourhood of the nodes */
	std::vector<std::size_t> node_id_colour;

	/** the best clique size (exact or estimated) that was achieved when using the node as the root */
	std::vector<std::size_t> node_id_clique_size;

	/** the best clique found so far */
	std::vector<Node_T> best_clique;

	/** the cardinality of the best clique found so far */
	size_t best_cardinality;

	/**
	 * Recursive function
	 */
	void recursive_max_clique(std::size_t depth, std::set<std::size_t> cand, std::vector<std::size_t> & current_clique){
		if(cand.size()==0){
			// Current clique is maximal, and has current best cardinality;
			// - we need to update current best clique
			best_clique=current_clique;
			best_cardinality = depth;
			return;
		}

		if(depth==0){
			// We are at the root of exploration tree
			// - All node must be explored, but in reverse order (best first)
			std::set<std::size_t>::reverse_iterator it(cand.rbegin());
			while(it != cand.rend()){
				size_t new_node = *it;
				//if it can lead to a better clique, recursively extend it
				if(1 + node_id_colour[new_node] > best_cardinality){
					current_clique.push_back(new_node);
					recursive_max_clique(depth+1, successors[new_node], current_clique);
					current_clique.pop_back();
				}
				//update clique size of the node for later computation
				node_id_clique_size[new_node]=best_cardinality;
				it++;
			}
		}

		// Otherwise, we maximally extend the current clique with each element of cand
		std::set<std::size_t>::iterator it(cand.begin());
		bool fertile( true  );
		while(it != cand.end() and fertile){
			size_t new_node = *it;
			if(depth + node_id_clique_size[new_node] > best_cardinality){
				if(depth + 1 + node_id_colour[new_node] > best_cardinality){
					std::set<size_t> new_cand;
					std::set_intersection(cand.begin(),cand.end(),successors[new_node].begin(),successors[new_node].end(), std::inserter(new_cand,new_cand.begin()));
					if(depth + 1 + new_cand.size() > best_cardinality){
						//Fertile branch, making recursive call
						current_clique.push_back(new_node);
						recursive_max_clique(depth+1, new_cand, current_clique);
						current_clique.pop_back();
					}
				}
			}
			else{
				fertile=false;
			}
			it++;
		}
	};

public:
	/**
	 * Constructor.
	 * - (1) Reorder the vertices according to the number of colours in their neighbourhood,
	 * - (2) Construct successor sets (according to the reordering)
	 */
	Max_Clique(Graph_T & p_graph):
		my_graph(p_graph),
		nb_node(boost::num_vertices(my_graph)),
		node_id_clique_size(nb_node, 0),
		best_cardinality(0)
	{
		//Updating colour map
		std::vector<std::size_t> colouring_vec(boost::num_vertices(my_graph));
		boost::iterator_property_map<std::size_t*, vertex_index_map>
		  colouring(&colouring_vec.front(), boost::get(boost::vertex_index, my_graph));
		int graph_colour_number(boost::sequential_vertex_coloring(my_graph, colouring));

		//Reorder nodes by increasing number of neighbour colours
		std::multimap<std::size_t, Node_T> adjacent_colour_sorter;
		for(std::pair<Node_Iterator_T, Node_Iterator_T> vs(boost::vertices(my_graph)); vs.first != vs.second; ++vs.first){
			Node_T node_u(*vs.first);
			// putting adjacent vertices colours into a set, for counting
			std::set<int> local_colours;
			for(std::pair<Out_Iterator_T, Out_Iterator_T> av(boost::out_edges(node_u, my_graph)); av.first != av.second; ++av.first){
			  Node_T node_v(boost::target(*av.first, my_graph));
				local_colours.insert( colouring_vec[node_v] );
			}
			adjacent_colour_sorter.insert(std::pair<int, Node_T>(local_colours.size(),node_u));
		}

		//updating node list and colour list
		ordered_node_list.clear();
		node_id_colour.clear();
		for(typename std::multimap<Node_Size_T, Node_T>::iterator it(adjacent_colour_sorter.begin()); it != adjacent_colour_sorter.end(); ++it){
			ordered_node_list.push_back((*it).second);
			node_id_colour.push_back((*it).first);
		}

		//fill successor list (slow but simple O(n^2) version)
		successors.clear();
		successors.resize(nb_node);
		full_set.clear();
		for(size_t u(0); u<nb_node; ++u){
			full_set.insert(u);
			Node_T & node_u(ordered_node_list[u]);
			for(size_t v(u+1); v<nb_node; ++v){
				Node_T & node_v(ordered_node_list[v]);
				//if (u,v) in E
				if(boost::edge(node_u,node_v, my_graph).second or boost::edge(node_v,node_u, my_graph).second){
				  successors[u].insert(v);
				}
			}
		}

		std::cout << "Graph statistics: #node = " << nb_node << ", #edge = " << boost::num_edges(my_graph) << ", #colour = " << graph_colour_number << std::endl;
	};

	~Max_Clique(){;};


	/**
	 * Find the maximum cardinality clique in the graph
	 * - it is a wrapper for the recursive function
	 */
	void max_clique(){
		std::vector<std::size_t> current_clique;
		recursive_max_clique(0, full_set, current_clique);
	};

	/**
	 * A simple function that retrieve maximum clique
	 */
	std::vector<Node_T> get_best_clique(){
		std::vector<Node_T> node_clique;
		for(std::vector<std::size_t>::iterator it(best_clique.begin()); it!=best_clique.end(); ++it){
			Node_T node_u( ordered_node_list[*it]  );
			node_clique.push_back( node_u );
		}
		return(node_clique);
	}

};

#endif /* MAX_CLIQUE_H_ */
