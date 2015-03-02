//! \sbl_add_executable_to_Core{sbl-minimal-spanning-forest.exe, From two dD point clouds, constructs a bipartite graph where the edges are weighted by the distances between the points, and computes the MSF, Minimal_spanning_forest}

#include <CGAL/Cartesian_d.h>
#include <SBL/Models/Points_d_file_loader.hpp>
#include <SBL/CADS/Minimal_spanning_forest_Boruvka.hpp>
#include <boost/graph/adjacency_list.hpp>

typedef double                                      FT;
typedef CGAL::Cartesian_d<FT>                       K;
typedef K::Point_d                                  Point;

typedef SBL::Models::T_Points_d_file_loader<Point>  Points_loader;

typedef K::Squared_distance_d                       Squared_distance;

typedef boost::adjacency_list<boost::vecS, boost::vecS, boost::undirectedS, 
			      Point, 
			      boost::property<boost::edge_weight_t, FT> >   Graph;

typedef boost::graph_traits<Graph>::vertex_descriptor                       Vertex;

typedef boost::graph_traits<Graph>::edge_descriptor                         Edge;

typedef SBL::CADS::T_Minimal_spanning_forest_Boruvka<Graph>                 MSF_builder;

typedef MSF_builder::Minimal_spanning_forest                                Minimal_spanning_forest;

int num_source_vertices;

void parse_command_line(int argc, char*argv[], Points_loader& loader)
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
	  std::cerr << "" << std::endl;
	  std::cerr << desc << std::endl;
	  exit(EXIT_SUCCESS);
	}  
      
      std::string message;
      if(!loader.check_options(message))
	{
	  std::cerr << message << std::endl;
	  exit(EXIT_FAILURE);
	}  
    }
  catch(std::exception& e) 
    {
      std::cerr << "Program options error: " << e.what() << std::endl;
      std::exit(1);
    }

}

template <class InputIterator>
void create_bipartite_graph(
InputIterator begin_1, InputIterator end_1, InputIterator begin_2, InputIterator end_2, Graph& G)
{
  //add the vertices
  for(InputIterator it = begin_1; it != end_1; it++)
    boost::add_vertex(*it, G);
  num_source_vertices = boost::num_vertices(G);
  // unsigned nb_first_vertices = boost::num_vertices(G);
  //printf ("nb sommets %d\n",nb_first_vertices);
  for(InputIterator it = begin_2; it != end_2; it++)
    boost::add_vertex(*it, G);

  //add all edges of the bipartite graph
  // nb: the above functor Squared_distance is used to the dist. between 2 vertices
  for(unsigned i = 0; i < num_source_vertices; i++)
    for(unsigned j = num_source_vertices; j < boost::num_vertices(G); j++)
      boost::put(boost::edge_weight, G, boost::add_edge(i, j, G).first, 
		 sqrt(Squared_distance()(G[i], G[j])));
}

int main(int argc, char *argv[])
{
  Points_loader loader;
  
  parse_command_line(argc, argv, loader);
  
  loader.load(true, std::cout);
  assert(loader.get_number_of_data() == 2);
  
  Graph G;
  create_bipartite_graph(loader.get_data(0).begin(),loader.get_data(0).end(),
			 loader.get_data(1).begin(),loader.get_data(1).end(),
			 G);
  
  // std::vector<Edge> msf;
  std::set<Edge> msf;
  // std::multiset<Edge> msf;
  MSF_builder builder;
  builder(G, std::inserter(msf, msf.begin()));
  
  std::ofstream out("msf.txt");
  
  FT total_weight_msf = 0.0;
  for(std::set<Edge>::iterator it = msf.begin() ; it != msf.end() ; ++it)
    {
      Edge e = *it;
      unsigned index_1 = boost::source(e, G);
      unsigned index_2 = boost::target(e, G);
      total_weight_msf = total_weight_msf + boost::get(boost::edge_weight, G, e);

      // record the set of edges: u1, ..., un for source nodes and v1, ..., vm for demand nodes
      if(index_1 < num_source_vertices) {
	index_2 = index_2 - num_source_vertices;
	out << "u" << index_1 << " v" << index_2 << " " << boost::get(boost::edge_weight, G, e) << std::endl;
      } else {
	index_1 = index_1 - num_source_vertices;
	out << "u" << index_2 << " v" << index_1 << " " << boost::get(boost::edge_weight, G, e) << std::endl;
      }
    }
  printf("Total weight of MSF = %f\n",total_weight_msf);

  Minimal_spanning_forest MSF;
  builder(G, MSF);
  
  // with vector
  /*
  bool source_first = false; // to indicate if the edge has been chosen by the source incident node or the demand incident node
  for(unsigned i = 0; i < msf.size(); i++)
    {
      unsigned index_1 = boost::source(msf[i], G);
    if(index_1 >= num_source_vertices)
      index_1 -= num_source_vertices;
    unsigned index_2 = boost::target(msf[i], G);
    if(index_2 >= num_source_vertices)
      index_2 -= num_source_vertices;
      if(index_1 == 0)
	source_first = !source_first;
      if(source_first) {
	out << "u" << index_1 << " v" << index_2 << " " << boost::get(boost::edge_weight, G, msf[i]) << std::endl;
      } else {
	out << "v" << index_1 << " u" << index_2 << " " << boost::get(boost::edge_weight, G, msf[i]) << std::endl;
      }
    }
  */

  out.close();

  return 0;
}
