#include <CGAL/Cartesian_d.h>

#include <SBL/Models/Points_d_file_loader.hpp>
#include <SBL/Modules/Nearest_neighbors_graph_builder_module.hpp>


#include <SBL/CADS/Tomato.hpp>
#include <boost/program_options.hpp>
#include <SBL/CADS/Persistence_toolbox.hpp>

class Traits
{
public:

  typedef CGAL::Cartesian_d<double>                                                     K;

  typedef boost::adjacency_list<boost::vecS, boost::vecS, boost::undirectedS, K::FT, 
				boost::property<boost::edge_weight_t, K::FT> >          Graph;
  typedef boost::graph_traits<Graph>::vertex_descriptor                                 Vertex;

  class Get_height
  {
  public:
    inline const K::FT& operator()(Vertex u, const Graph& G)const
    {
      return G[u];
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


};

typedef SBL::Models::T_Points_d_file_loader<Traits::K::Point_d>        File_loader;
typedef SBL::Modules::T_Nearest_neighbors_graph_builder_module<Traits> NNG_module;


typedef SBL::CADS::T_Tomato<Traits::Nearest_neighbors_graph, 
			    Traits::Get_height,
			    Traits::Get_approximated_gradient>         Tomato;
typedef Tomato::Intervals                                              Intervals;

void parse_command_line(int argc, char*argv[], File_loader& loader, K::FT& persistence)
{
  try
    {
      boost::program_options::options_description desc("Options");
      desc.add_options()
	("help,h","Print this help message.")
	("persistence,p",boost::program_options::value<K::FT>(&persistence)->default_value(0), "Persistence threshold.");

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
  K::FT persistence = 0;
  File_loader loader;
  parse_command_line(argc, argv, loader, persistence);
  loader.load(true, std::cout);
  Intervals intervals;


  Tomato tomato(loader.get_graph(), persistence, intervals);
  tomato.rerun(persistence);

  Persistence_diagram_DS persistence_diagram(intervals);
  persistence_diagram.compute_persistence_diagram("sbl-tomato_");
}
