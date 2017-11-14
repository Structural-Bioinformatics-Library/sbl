//! \sbl_add_program_to_Applications{sbl-landexp-graph-star.exe, Returns the set of vertices in the star of an input vertex in an input graph\, and sorts this output by increasing edge weight, Landscape_explorer}

#include "Graph_loader.hpp"
#include <boost/program_options.hpp>
#include <map>

typedef double                                          NT;
typedef boost::adjacency_list<boost::vecS, boost::vecS,
			      boost::undirectedS,
			      boost::no_property,
			      boost::property<boost::edge_weight_t, NT> >   Graph;
typedef boost::graph_traits<Graph>                      Graph_traits;
typedef Graph_traits::vertex_descriptor                 Vertex;
typedef Graph_traits::edge_descriptor                   Edge;
typedef Graph_traits::out_edge_iterator                 Out_edges_iterator;
typedef SBL::Models::T_Graph_loader<Graph, NT>          Graph_loader;

void parse_command_line(int argc, char *argv[], Graph_loader& loader, std::size_t& v, int& n)
{
  boost::program_options::options_description description("General Options");
  bool is_help = true;
  description.add_options()
    ("help,h",
     boost::program_options::bool_switch(&is_help)->default_value(false), 
     "Print this help message.");
  boost::program_options::options_description graph_options = loader.add_options();
  graph_options.add_options()
    ("vertex",
     boost::program_options::value<std::size_t>(&v)->default_value(0), 
     "Vertex from which the star is computed.")
    ("num",
     boost::program_options::value<int>(&n)->default_value(-1), 
     "Number of neighbors to get (if negative, take all of them.");
  description.add(graph_options);
  boost::program_options::command_line_parser parser(argc,argv);
  parser.allow_unregistered().options(description);
  boost::program_options::parsed_options parsed = parser.run();
  boost::program_options::variables_map vm;   
  boost::program_options::store(parsed, vm);
  boost::program_options::notify(vm); // recognized options
  std::vector<std::string> unknown_options = boost::program_options::collect_unrecognized(parsed.options, boost::program_options::include_positional);
      
  if (!unknown_options.empty())
    {
      std::cerr << "Fatal error: unrecognized option(s): ";
      std::copy(unknown_options.begin(),unknown_options.end(),std::ostream_iterator<std::string>(std::cerr," "));
      std::cerr << "\n";
      exit(EXIT_FAILURE);
    }
    
  if(argc < 2 || is_help)
    { 
      std::cout << description << std::endl;
      exit(EXIT_SUCCESS);
    }
                
}

int main(int argc, char *argv[])
{
  Graph_loader loader;
  Vertex v;
  int n = -1;
  parse_command_line(argc, argv, loader, v, n);  
  loader.load();
  Graph& G = loader.get_graph();
  
  std::map<NT, Vertex> star;
  for(Out_edges_iterator it = boost::out_edges(v, G).first; it != boost::out_edges(v, G).second; it++)
    star.insert(std::make_pair(boost::get(boost::edge_weight, G, *it), boost::target(*it, G)));

  std::size_t i = 0;
  for(std::map<NT, Vertex>::const_iterator it = star.begin(); it != star.end() && (n < 0 || i < n); it++, i++)
    std::cout << it->second << " " << it->first << std::endl;
  
  return 0;
}

