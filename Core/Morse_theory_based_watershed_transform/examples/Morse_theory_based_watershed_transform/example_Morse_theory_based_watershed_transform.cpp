#include "ABS-core/CADS/Morse_theory_based_watershed_transform.hpp"
#include <ABS-core/CADS/Elevated_graph_traits.hpp>
#include <boost/graph/adjacency_list.hpp>

struct Sample
{
  double height;
  inline Sample(double h = 0) : height(h){}
};


struct Function
{
  typedef double FT;
  Function(void){}
  FT operator()(Sample* s)const
  {
    return s->height;
  }
};

typedef CADS::T_Elevated_graph_traits<Sample*, Function>  Elevated_graph_traits;
typedef Elevated_graph_traits::Graph                      Graph;
typedef boost::graph_traits<Graph>::vertex_descriptor     Vertex;
typedef boost::graph_traits<Graph>::edge_descriptor       Edge;

typedef CADS::T_Morse_theory_based_watershed_transform_for_minima<Elevated_graph_traits> Morse_theory_based_watershed_transform_for_minima;
typedef CADS::T_Morse_theory_based_watershed_transform_for_maxima<Elevated_graph_traits> Morse_theory_based_watershed_transform_for_maxima;

int main(int argc, char *argv[]){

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
  vertices.push_back(boost::add_vertex(new Sample(4), G));
  vertices.push_back(boost::add_vertex(new Sample(6), G));
  vertices.push_back(boost::add_vertex(new Sample(4), G));
  vertices.push_back(boost::add_vertex(new Sample(5), G));
  vertices.push_back(boost::add_vertex(new Sample(1), G));
  vertices.push_back(boost::add_vertex(new Sample(4), G));
  vertices.push_back(boost::add_vertex(new Sample(3), G));
  vertices.push_back(boost::add_vertex(new Sample(5), G));
  vertices.push_back(boost::add_vertex(new Sample(0), G));

  for(unsigned i = 1; i < vertices.size(); i++)
    boost::add_edge(vertices[i-1], vertices[i], G);

  Morse_theory_based_watershed_transform_for_minima Tm(G);
  Morse_theory_based_watershed_transform_for_maxima TM(G);


  std::cout << "Watershed transform for Minima: " << std::endl << std::endl;
  std::vector<double> critical_thresholds;
  critical_thresholds.push_back(0);
  Tm.get_critical_thresholds(std::back_inserter(critical_thresholds));
  for(unsigned i = 0; i < critical_thresholds.size(); i++)
    {
      std::cout << "threshold is " << critical_thresholds[i] << std::endl;
      std::cout << "number of minima: " << Tm.get_number_of_minima(critical_thresholds[i]) << std::endl;
      std::cout << "number of saddles: " << Tm.get_number_of_saddles(critical_thresholds[i]) << std::endl << std::endl;
    }

  std::cout << "Finite persistence intervals: " << std::endl;
  std::vector<std::pair<double, double> > intervals;
  Tm.get_finite_persistence_intervals(std::back_inserter(intervals), 0);
  for(unsigned i = 0; i < intervals.size(); i++)
    std::cout << "[" << intervals[i].first << ", " << intervals[i].second << "]" << std::endl;
  std::cout << std::endl;


  std::cout << "Watershed transform for Maxima: " << std::endl << std::endl;
  critical_thresholds.clear();
  critical_thresholds.push_back(0);
  TM.get_critical_thresholds(std::back_inserter(critical_thresholds));
  for(unsigned i = 0; i < critical_thresholds.size(); i++)
    {
      std::cout << "threshold is " << critical_thresholds[i] << std::endl;
      std::cout << "number of maxima: " << TM.get_number_of_maxima(critical_thresholds[i]) << std::endl;
      std::cout << "number of saddles: " << TM.get_number_of_saddles(critical_thresholds[i]) << std::endl << std::endl;
    }

  std::cout << "Finite persistence intervals: " << std::endl;
  intervals.clear();
  TM.get_finite_persistence_intervals(std::back_inserter(intervals), 0);
  for(unsigned i = 0; i < intervals.size(); i++)
    std::cout << "[" << intervals[i].first << ", " << intervals[i].second << "]" << std::endl;
  std::cout << std::endl;

  //delete pointers
  for(unsigned i = 0; i < vertices.size(); i++)
    delete G[vertices[i]];
  G.clear();

  return 0;


}
