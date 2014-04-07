#include <iostream>
#include <boost/graph/adjacency_list.hpp>
#include <ABS-core/CADS/Maximal_clique_finder.hpp>

typedef boost::adjacency_list<boost::vecS, boost::vecS, boost::undirectedS> Graph;
typedef boost::graph_traits<Graph>::vertex_descriptor Vertex;
typedef CADS::T_Maximal_clique_finder<Graph> Finder;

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

	Graph G;
	std::vector<Vertex> vertices;

	//adding vertices
	for(unsigned i = 0; i < 6; i++)
	  vertices.push_back(boost::add_vertex(G));
	
	//adding edges
	boost::add_edge(vertices[0], vertices[2], G);
	boost::add_edge(vertices[1], vertices[2], G);
	boost::add_edge(vertices[1], vertices[3], G);
	boost::add_edge(vertices[1], vertices[5], G);
	boost::add_edge(vertices[2], vertices[3], G);
	boost::add_edge(vertices[2], vertices[4], G);
	boost::add_edge(vertices[2], vertices[5], G);
	boost::add_edge(vertices[3], vertices[5], G);
	boost::add_edge(vertices[4], vertices[5], G);

	std::cout << std::endl;
	std::cout << "  (0)       (1)\n";
	std::cout << "     \\     / | \\ \n";
	std::cout << "      \\   /  |  \\ \n";
	std::cout << "       (2)---|---(3)\n";
	std::cout << "      /   \\  |  / \n";
	std::cout << "     /     \\ | / \n";
	std::cout << "  (4)-------(5)\n";
	std::cout << std::endl;

	Finder finder;
	std::vector<Vertex> clique;
	finder(G, std::back_inserter(clique));

	std::cout <<  "Maximum clique has " << clique.size() << " vertices: {";
	for(unsigned i = 0; i< clique.size() -1; i++)
	  std::cout << clique[i] << ",";
	std::cout << clique[clique.size()-1] << "}" << std::endl;
}

