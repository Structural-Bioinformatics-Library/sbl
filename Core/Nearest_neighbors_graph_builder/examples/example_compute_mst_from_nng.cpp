#include <SBL/GT/Nearest_neighbors_graph_builder.hpp>
#include <SBL/CSB/Least_RMSD_cartesian.hpp>
#include <SBL/GT/ANN_metric_space_proximity_tree.hpp>
#include <SBL/GT/ANN_meta.hpp>
#include <fstream>
#include <iostream>
#include <CGAL/Cartesian_d.h> 
#include <boost/graph/connected_components.hpp>
#include <boost/graph/kruskal_min_spanning_tree.hpp>
#include <boost/timer/progress_display.hpp>
#include <SBL/CSB/Conformation_traits_point_d.hpp> 

typedef CGAL::Cartesian_d<double> K;
typedef K::Point_d                Point_d;

typedef boost::property<boost::edge_weight_t, double>                                                           Edge_property;
typedef boost::adjacency_list<boost::vecS, boost::vecS, boost::undirectedS, Point_d, Edge_property> Graph;
typedef boost::graph_traits<Graph>::vertex_descriptor                                                           Vertex;
typedef boost::graph_traits<Graph>::edge_descriptor                                                             Edge;

typedef SBL::CSB::T_Least_RMSD_cartesian<Point_d> Distance_base;

class Distance : public Distance_base
{
public:
  typedef Vertex Point;
  Graph* graph_ptr;
  inline Distance(Graph* graph = NULL)
    : graph_ptr(graph)
  {
    assert(graph != NULL);
  }
  inline Distance_base::FT operator()(Vertex p, Vertex q)
  {
    return Distance_base::operator()((*this->graph_ptr)[p], (*this->graph_ptr)[q]);
  }
};

class Is_less_edge
{
public:
  Graph* graph_ptr;
  inline Is_less_edge(Graph* graph = NULL)
    : graph_ptr(graph)
  {
    assert(graph != NULL);
  }
  inline bool operator()(const Edge& e, const Edge& f) const
  {
    return boost::get(boost::edge_weight, *this->graph_ptr, e) < boost::get(boost::edge_weight, *this->graph_ptr, f);
  } 

};

typedef SBL::GT::T_ANN_metric_space_proximity_tree<Distance>      ANN_proximity_tree;
typedef SBL::GT::T_ANN_meta<ANN_proximity_tree>                   ANN;
typedef SBL::GT::Nearest_neighbors_graph_builder_with_edge_weight NNG_builder;

int main(int argv, char** argc)
{

  if(argv < 3)
    return 1;

  std::vector<Point_d> conformations;
  std::ifstream in(argc[1]);

  do
    {
      Point_d p;
      in >> p;
      if(in.eof())
	 continue;
      conformations.push_back(p);
    }
  while(!in.eof());
  in.close();

  unsigned nb_nn_max = atoi(argc[2]);

  Graph G;
  NNG_builder builder;
  builder(conformations.begin(), conformations.end(), G);

  Distance dist(&G);
  ANN query(dist);

  query.set_query_type(ANN::ANN_BY_K);
  query.insert(boost::vertices(G).first, boost::vertices(G).second);

  bool is_connected = false;
  unsigned knn = 1;
    do
      {
	std::cout << "Computing NNG with k = " << knn << std::endl;
	boost::timer::progress_display progress(boost::num_vertices(G));
	//use this syntax for keeping the existing edges when recomputing the nearest neighbors.
	query.set_number_of_neighbors(knn);
	for(boost::graph_traits<Graph>::vertex_iterator it = boost::vertices(G).first; it != boost::vertices(G).second; it++)
	  {
	    builder(*it, query, G);
	    ++progress;
	  }

	std::vector<Vertex> component(boost::num_vertices(G));
	is_connected = (boost::connected_components(G, &component[0]) == 1);

	if(!is_connected)
	  {
	    knn++;
	    std::cerr << "Connecting NNG failed: try with knn = " << knn << std::endl << std::endl;
	  }
      }
    while(!is_connected && knn <= nb_nn_max);

  if(!is_connected)
    {
      std::cerr << "Connecting NNG failed with maximal number of neighbors: aborting application" << std::endl;
      return 1;
    }


  std::multiset<Edge, Is_less_edge> spanning_tree(&G);
  boost::kruskal_minimum_spanning_tree(G, std::inserter(spanning_tree, spanning_tree.begin()));

  std::cout << "Largest LRMSD over edges of the MST is: " << boost::get(boost::edge_weight, G, *spanning_tree.rbegin()) << std::endl;

  return 0;
}
