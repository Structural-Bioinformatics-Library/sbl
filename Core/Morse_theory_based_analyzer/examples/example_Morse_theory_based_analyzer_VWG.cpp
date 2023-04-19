#include <SBL/Modules/Morse_theory_based_analyzer_module.hpp>
#include "Graph_loader.hpp"


class Traits
{
public:
  typedef double NT;
  typedef boost::adjacency_list<boost::vecS, boost::vecS, boost::undirectedS, 
				NT, 
				boost::property<boost::edge_weight_t, NT> >   Graph;

  class Get_weight
  {    
    typedef boost::graph_traits<Graph>                               Graph_traits;
    typedef Graph_traits::vertex_descriptor                 Vertex;
    typedef Graph_traits::edge_descriptor                   Edge;
  public:
    typedef Vertex                                                   value_type;
    typedef NT                                                       FT;    
    inline FT operator()(Vertex u, const Graph& G)const
    {
      return G[u];
    }
  };
};


typedef SBL::Models::T_Graph_loader<Traits::Graph, Traits::NT>  Graph_loader;
typedef SBL::Modules::T_Morse_theory_based_analyzer_for_vertex_weighted_graph_module<Traits> MTB_analyzer_module;

int main(int argc, char *argv[]){
  
  if(argc < 3)
    return 0;

  Graph_loader loader;
  loader.s_vertex_weights_file_name = argv[1];
  loader.s_edges_file_name = argv[2];
  loader.load(true);
  
  MTB_analyzer_module module;
  module.get_weighted_graph() = &loader.m_graph;
  module.get_Morse_function() = new MTB_analyzer_module::Morse_function();
  
  module.run(3, std::cout);
  module.statistics(std::cout);
  module.report("example_Morse_theory_based_analyzer_VWG_");

  return 0;
}
