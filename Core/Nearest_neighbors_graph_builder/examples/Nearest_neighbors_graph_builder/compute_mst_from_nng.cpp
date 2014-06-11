#include <SBL/CADS/Nearest_neighbors_graph_builder.hpp>
#include <SBL/CSB/Least_RMSD_cartesian.hpp>
#include <SBL/CADS/ANN_metric_space_proximity_tree.hpp>
#include <SBL/CADS/ANN_meta.hpp>
#include <fstream>
#include <iostream>
#include <CGAL/Cartesian_d.h> 


typedef CGAL::Cartesian_d<double> K;
typedef K::Point_d                Point_d;

struct Conformation : public Point_d
{
  typedef Point_d Base;
  int index;
  static unsigned count;
  inline Conformation(void)
    : Base(),
      index(-1)
  {
  }
  template <class InputIterator>
  inline Conformation(unsigned dim, InputIterator begin, InputIterator end)
    : Base(dim, begin, end),
      index(count++)
  {
  }

  friend inline bool operator<(const Conformation& p, const Conformation& q)
  {
    assert(p.index >= 0 && q.index >= 0);
    return p.index < q.index;
  }
};

unsigned Conformation::count = 0;

typedef boost::property<boost::edge_weight_t, double>                                                            Edge_property;
typedef boost::adjacency_list<boost::vecS, boost::vecS, boost::undirectedS, Point_d, Edge_property> Graph;
typedef boost::graph_traits<Graph>::vertex_descriptor                                                           Vertex;

typedef SBL::CSB::T_Least_RMSD_cartesian<Point_d> Distance_base;

struct Distance : Distance_base
{
  typedef Vertex Point;
  Graph* graph_ptr;
  Distance(Graph* graph = NULL)
    : graph_ptr(graph)
  {
    assert(graph != NULL);
  }
  inline Distance_base::FT operator()(Vertex p, Vertex q)const
  {
    return Distance_base::operator()((*this->graph_ptr)[p], (*this->graph_ptr)[q]);
  }
};

typedef SBL::CADS::T_ANN_metric_space_proximity_tree<Distance>      ANN_proximity_tree;
typedef SBL::CADS::T_ANN_meta<ANN_proximity_tree>                   ANN;
typedef SBL::CADS::Nearest_neighbors_graph_builder_with_edge_weight NNG_builder;

int main(int argv, char** argc){

  if(argv < 3)
    return 1;

  std::vector<Point_d> conformations;
  std::ifstream in(argc[1]);

  do
    {
      Conformation p;
      in >> p;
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
  while(is_connected)
    do
      {
	query.set_number_of_neighbors(knn);
	builder(query, G);

	//check number of ccs: should be one:
	// boost::connected_components(G, p, d);

	if(!is_connected)
	  {
	    knn++;
	    std::cerr << "Connecting NNG failed: try with knn = " << knn << std::endl;
	  }
      }
    while(!is_connected || knn <= nb_nn_max);

  if(!is_connected)
    {
      std::cerr << "Connecting NNG failed with maximal number of neighbors: aborting application" << std::endl;
      return 1;
    }


  //Here: compute the MST of NNG (kurskall algorithm with boost), then
  //look for the edge with the largest weight.


  std::cout << "G has " << boost::num_vertices(G) << " vertices and " 
	    << boost::num_edges(G) << " edges." << std::endl;
  return 0;
}
