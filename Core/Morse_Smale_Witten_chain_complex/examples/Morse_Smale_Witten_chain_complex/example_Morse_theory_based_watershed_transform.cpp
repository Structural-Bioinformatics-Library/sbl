#include <SBL/GT/Morse_theory_based_watershed_transform.hpp>
#include <boost/graph/adjacency_list.hpp>
#include <iostream>


typedef boost::adjacency_list<boost::vecS, boost::vecS, boost::undirectedS, int>         Graph;
typedef boost::graph_traits<Graph>::vertex_descriptor                                    Vertex;
typedef boost::graph_traits<Graph>::edge_descriptor                                      Edge;

struct Get_adjacent_vertices
{
  const Graph* G;
  template <class OutputIterator>
  inline OutputIterator operator()(Vertex u, OutputIterator out)const
  {
    return std::copy(boost::adjacent_vertices(u, *G).first, boost::adjacent_vertices(u, *G).second, out);
  }
};

struct Get_height
{
  typedef int FT;
  const Graph* G;
  int operator()(Vertex u)const
  {
    return (*G)[u];
  }
};

struct Get_reversed_height
{
  typedef int FT;
  const Graph* G;
  int operator()(Vertex u)const
  {
    return -(*G)[u];
  }
};

typedef SBL::GT::T_Morse_theory_based_watershed_transform
<Vertex, Get_adjacent_vertices, Get_height>                   Watershed_transform_minima;
typedef SBL::GT::T_Morse_theory_based_watershed_transform
<Vertex, Get_adjacent_vertices, Get_reversed_height>          Watershed_transform_maxima;
typedef Watershed_transform_minima::Vertex_set_partition      Vertex_set_partition;
//typedef Watershed_transform_minima::Persistent_vertices_vector     Persistence_intervals;
//typedef Watershed_transform_minima::Persistent_vertices_set        Persistence_intervals;
typedef Watershed_transform_minima::Persistence_diagram             Persistence_intervals;

int main(int argc, char *argv[]){

  int n = 0;
  if(argc > 1)
    n = atoi(argv[1]);

  std::cout << "Landscape is: " << std::endl;
  std::cout << "\\     _" << std::endl;
  std::cout << " \\   / \\   _             _" << std::endl;
  std::cout << "  \\_/   \\_/ \\       _   / \\ " << std::endl;
  std::cout << "             \\     / \\_/   \\ " << std::endl;
  std::cout << "              \\   /         \\ " << std::endl;
  std::cout << "               \\_/           \\ " << std::endl;
  std::cout << "                              \\_/ " << std::endl;

  std::cout << "   0  1  2 3    4   5 6  7     8" << std::endl;

  Graph G;
  std::vector<Vertex> vertices;
  vertices.push_back(boost::add_vertex(4, G));
  vertices.push_back(boost::add_vertex(6, G));
  vertices.push_back(boost::add_vertex(4, G));
  vertices.push_back(boost::add_vertex(5, G));
  vertices.push_back(boost::add_vertex(1, G));
  vertices.push_back(boost::add_vertex(4, G));
  vertices.push_back(boost::add_vertex(3, G));
  vertices.push_back(boost::add_vertex(5, G));
  vertices.push_back(boost::add_vertex(0, G));

  for(unsigned i = 1; i < vertices.size(); i++)
    boost::add_edge(vertices[i-1], vertices[i], G);

  Get_adjacent_vertices  get_adjacency;       get_adjacency.G = &G;
  Get_height             get_height;          get_height.G = &G;
  Get_reversed_height    get_reversed_height; get_reversed_height.G = &G;

  Watershed_transform_minima transform_minima(get_adjacency, get_height);
  Watershed_transform_maxima transform_maxima(get_adjacency, get_reversed_height);
  Vertex_set_partition   partitions;
  Persistence_intervals persistences_1(get_height);

  std::cout << "Watershed transform for Minima: " << std::endl;
  if(n > 0)
    transform_minima(vertices.begin(), vertices.end(), partitions, std::inserter(persistences_1, persistences_1.begin()), n);
  else
    transform_minima(vertices.begin(), vertices.end(), partitions, std::inserter(persistences_1, persistences_1.begin()));
  std::cout << "Number of partitions: " << partitions.get_number_of_partitions() << std::endl;
  for(Vertex_set_partition::Anchors_iterator it = partitions.anchors_begin(); it != partitions.anchors_end(); it++)
    {
      for(Vertex_set_partition::Partition_iterator jt = partitions.partition_begin(*it); jt != partitions.partition_end(*it); jt++)
  	std::cout << (*jt) << " " << std::flush;
      std::cout << std::endl;
    }
  std::cout << std::endl;

  std::cout << "Watershed transform for Maxima: " << std::endl;
  Persistence_intervals persistences_2(get_reversed_height);
  if(n > 0)
    transform_maxima(vertices.begin(), vertices.end(), partitions, std::inserter(persistences_2, persistences_2.begin()), -n);
  else
    transform_maxima(vertices.begin(), vertices.end(), partitions, std::inserter(persistences_2, persistences_2.begin()));
  std::cout << "Number of partitions: " << partitions.get_number_of_independent_sets() << std::endl;
  for(Watershed_transform_minima::Vertex_set_partition::Anchors_iterator it = partitions.anchors_begin(); it != partitions.anchors_end(); it++)
    {
      for(Watershed_transform_minima::Vertex_set_partition::Partition_iterator jt = partitions.partition_begin(*it); jt != partitions.partition_end(*it); jt++)
  	std::cout << (*jt) << " " << std::flush;
      std::cout << std::endl;
    }
  std::cout << std::endl;

  return 0;


}
