//! \sbl_add_executable_to_Core{sbl-minimal-spanning-forest.exe, From two dD point clouds, constructs a bipartite graph where the edges are weighted by the distances between the points, and computes the MSF, Minimal_spanning_forest}


#include <CGAL/Cartesian_d.h>
#include <SBL/Models/Points_d_file_loader.hpp>
#include <SBL/CADS/Minimal_spanning_forest_Boruvka.hpp>
#include <SBL/CSB/Least_RMSD_cartesian.hpp>
#include <boost/graph/adjacency_list.hpp>
#include <algorithm>
#include <boost/filesystem.hpp>

typedef double                                      FT;
typedef CGAL::Cartesian_d<FT>                       K;
typedef K::Point_d                                  Point;

typedef SBL::Models::T_Points_d_file_loader<Point>  Points_loader;

typedef K::Squared_distance_d                       Squared_distance;

typedef SBL::CSB::T_Least_RMSD_cartesian_with_chirality<Point>     Distance;

typedef boost::adjacency_list<boost::vecS, boost::vecS, boost::undirectedS, 
			      Point, 
			      boost::property<boost::edge_weight_t, FT> >   Graph;

typedef boost::graph_traits<Graph>::vertex_descriptor                       Vertex;

typedef boost::graph_traits<Graph>::edge_descriptor                         Edge;

typedef SBL::CADS::T_Minimal_spanning_forest_Boruvka<Graph>                 MSF_builder;

int num_source_vertices;
int num_demand_vertices;
std::string prefix_name;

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
  num_demand_vertices = boost::num_vertices(G) - num_source_vertices;

  //add all edges of the bipartite graph
  // nb: the above functor Squared_distance is used to the dist. between 2 vertices
  for(unsigned i = 0; i < num_source_vertices; i++) {
    for(unsigned j = num_source_vertices; j < boost::num_vertices(G); j++) {
      // add the edge of the bipartite
      boost::put(boost::edge_weight, G, boost::add_edge(i, j, G).first, Distance()(G[i], G[j]));
    }
  }



  // boost::filesystem::path path(my_string);
  // std::ostringstream file_oss;
  //  file_oss << "_nng_file_"  << path.stem().string() << "_";
  // prefix += file_oss.str();

  // the file that contains the distances between all the conformations
  std::string name = "sbl-MSF_" + prefix_name + "_all-distances.txt";
  std::ofstream out(name.c_str());
  // std::ofstream out("all-distances.txt");
  for(unsigned i = 0; i < boost::num_vertices(G); i++) {
    for(unsigned j = 0; j < boost::num_vertices(G); j++) {
      // write the distances between all the conformations
      out << Distance()(G[i], G[j]) << " ";
    }
    out << std::endl;
  }
  
  out.close();
}


int main(int argc, char *argv[])
{
  Points_loader loader;
  
  parse_command_line(argc, argv, loader);
  
  loader.load(true, std::cout);
 
  prefix_name = loader.get_output_prefix();

  assert(loader.get_number_of_data() == 2);
  
  Graph G;
  create_bipartite_graph(loader.get_data(0).begin(),loader.get_data(0).end(),
			 loader.get_data(1).begin(),loader.get_data(1).end(),
			 G);
  
  std::vector<Edge> msf;
  // std::set<Edge> msf;
  // std::multiset<Edge> msf;
  MSF_builder builder;
  builder(G, std::inserter(msf, msf.begin()));
  
  std::string name1 = "sbl-MSF_" + loader.get_output_prefix() + "_edges_msf.txt";
  std::ofstream out1(name1.c_str());
  // std::ofstream out1("_edges_msf.txt");

  int degrees[num_source_vertices + num_demand_vertices];
  for(int i = 0 ; i < num_source_vertices + num_demand_vertices; i++) {
    degrees[i] = 0;
  }
  
  FT total_weight_msf = 0.0;
  FT left_weight_msf = 0.0;
  FT right_weight_msf = 0.0;
 
  for(std::vector<Edge>::iterator it = msf.begin() ; it != msf.end() ; ++it)
    {
      Edge e = *it;
      unsigned index_1 = boost::source(e, G);
      unsigned index_2 = boost::target(e, G);
      total_weight_msf = total_weight_msf + boost::get(boost::edge_weight, G, e);

      // record the minimum weight among the edges of the bipartite
      // if(boost::get(boost::edge_weight, G, e) < minimum_bipartite_edge) {
      // minimum_bipartite_edge = boost::get(boost::edge_weight, G, e);
      // }

      // record the set of edges: u1, ..., un for source nodes and v1, ..., vm for demand nodes
      if(index_1 < num_source_vertices) {
	degrees[index_2] = degrees[index_2] + 1; 
	index_2 = index_2 - num_source_vertices;
	out1 << "u " << index_1 << " v " << index_2 << " " << boost::get(boost::edge_weight, G, e) << std::endl;
	degrees[index_1] = degrees[index_1] + 1;
	left_weight_msf = left_weight_msf + boost::get(boost::edge_weight, G, e);
      } else {
	degrees[index_1] = degrees[index_1] + 1;
	index_1 = index_1 - num_source_vertices;
	out1 << "u " << index_2 << " v " << index_1 << " " << boost::get(boost::edge_weight, G, e) << std::endl;
	degrees[index_2] = degrees[index_2] + 1;
	right_weight_msf = right_weight_msf + boost::get(boost::edge_weight, G, e);
      }
    }

  out1.close();

  std::string name2 = "sbl-MSF_" + loader.get_output_prefix() + "_weight_msf.txt";
  std::ofstream out2(name2.c_str());
  // std::ofstream out2("weight_msf.txt");
  out2 << "Num_source_vertices: " << num_source_vertices << std::endl;
  out2 << "Num_demand_vertices: " << num_demand_vertices << std::endl;
  out2 << "Total_weight_of_MSF: " << total_weight_msf << std::endl;
  out2 << "Average_weight_of_MSF: " << total_weight_msf/msf.size() << std::endl;
  out2 << "Left_average_weight_of_MSF: " << left_weight_msf/num_source_vertices << std::endl;
  out2 << "Right_average_weight_of_MSF: " << right_weight_msf/num_demand_vertices << std::endl;
  out2.close();

  std::string name3 = "sbl-MSF_" + loader.get_output_prefix() + "_degree_source_msf.txt";
  std::ofstream out3(name3.c_str());
  // std::ofstream out3("degree_source_msf.txt");

  // print the degrees of the source nodes
  for(int i = 0 ; i < num_source_vertices ; i++) {
    // printf("degree of u%d = %d\n",i,degrees[i]);
    out3 << "u" << i << " = " << degrees[i] << std::endl;
  }
  
  out3.close();



  std::string nameDegreeDemand = "sbl-MSF_" + loader.get_output_prefix() + "_degree_demand_msf.txt";
  std::ofstream outDegreeDemand(nameDegreeDemand.c_str());

  // print the degrees of the demand nodes
  for(int j = num_source_vertices; j < num_source_vertices + num_demand_vertices; j++) {
    outDegreeDemand << "v" << j << " = " << degrees[j] << std::endl;
  }
  
  outDegreeDemand.close();




  MSF_builder::Minimal_spanning_forest MSF;
  builder(G, MSF);

  MSF_builder::Minimal_spanning_graph MSG;
  builder(G, MSG);
  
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

  return 0;
}
