#include <CGAL/Cartesian_d.h>
#include <SBL/CADS/Tomato.hpp>
#include "Graph_loader.hpp"
#include <boost/program_options.hpp>
//#include <SBL/CADS/Persistence_diagram_builder.hpp>

typedef CGAL::Cartesian_d<double> K;

class EL_sample : public K::Point_d
{

private:

  K::FT    m_energy;

public:

  inline void set_energy(const K::FT& energy)
  {
    this->m_energy = energy;
  }

  inline const K::FT& get_energy(void)const
  {
    return this->m_energy;
  }

};

typedef EL_sample*                                                                            EL_sample_ptr;
typedef boost::adjacency_list<boost::vecS, boost::vecS, boost::undirectedS, EL_sample_ptr>    Graph;
typedef boost::graph_traits<Graph>::vertex_descriptor                                         Vertex;

class Get_height
{
public:
  inline const K::FT& operator()(Vertex u, const Graph& G)const
  {
    return G[u]->get_energy();
  }  
};

class Get_approximated_gradient
{
public:
  inline Vertex operator()(Vertex u, const Graph& G)const
  {
    std::vector<Vertex> adjacent_vertices(boost::adjacent_vertices(u, G).first,
					  boost::adjacent_vertices(u, G).second);
    Vertex v = u;
    for(unsigned i = 0; i < adjacent_vertices.size(); i++)
      {
	if(Get_height()(u, G) < Get_height()(adjacent_vertices[i], G))
	  continue;
	if(Get_height()(adjacent_vertices[i], G) < Get_height()(v, G))
	  v = adjacent_vertices[i];
      }
    return v;
  }  
};


typedef SBL::CADS::T_Tomato<Graph, Get_height, Get_approximated_gradient>                     Tomato;
typedef Tomato::Intervals                                                                     Intervals;
typedef SBL::Models::T_Graph_loader<Graph, double>                                            Graph_loader;

void parse_command_line(int argc, char*argv[], Graph_loader& loader)
{
  try
    {
      boost::program_options::options_description desc("Options");
      desc.add_options()
	("help,h","Print this help message.");

      desc.add(loader.add_options());
      boost::program_options::variables_map vm;        
      boost::program_options::command_line_parser parser(argc,argv);
      parser.allow_unregistered().options(desc);
      boost::program_options::parsed_options parsed=parser.run();
      boost::program_options::store(parsed, vm);
      boost::program_options::notify(vm); // recognized options
      
      if(vm.count("help"))
	{
	  std::cerr << "simple Tomato algorithm." << std::endl;
	  std::cerr << desc << std::endl;
	  exit(EXIT_SUCCESS);
	}  
      
    }
  catch(std::exception& e) 
    {
      std::cerr << "Program options error: " << e.what() << std::endl;
      std::exit(1);
    }

}

int main(int argc, char *argv[])
{
  Graph_loader loader;
  parse_command_line(argc, argv, loader);
  K::FT persistence_delta = 0;
  Intervals intervals;


  Tomato tomato(loader.get_graph(), persistence_delta, intervals);
  tomato.rerun(persistence_delta);
}
