
#include <SBL/IO/Transition_graph_serialize.hpp>

// algorithm
#include <SBL/CADS/Earth_mover_distance.hpp>

#include <boost/program_options.hpp>
namespace boost_po = boost::program_options;

#include <boost/graph/adjacency_list.hpp>
#include <boost/graph/connected_components.hpp>

#include <boost/filesystem.hpp>

//i===============================================================================
// 0. Vertex representation
//i===============================================================================
#include <CGAL/Cartesian_d.h>
//#include "Serialized_point_d.hpp"
#include <boost/serialization/list.hpp>

typedef CGAL::Cartesian_d<double>           Kernel_dD; 
typedef CGAL::Cartesian_d<double>::Point_d  Point_dD;
//typedef T_Serialized_point_d<Kernel_dD>     SPoint_dD;
typedef Kernel_dD::Squared_distance_d       Squared_distance_dD;



//i===============================================================================
// Transition graph
//i===============================================================================

#include <SBL/CSB/Transition_graph_traits_with_edge_transitions.hpp>
#include <SBL/IO/Transition_graph_serialize.hpp>

typedef SBL::CSB::T_Transition_graph_traits_with_edge_transitions<Point_dD, double> Transition_graph_traits;

typedef typename  Transition_graph_traits::Graph Graph;

#include "Earth_mover_distance_vertex_info.hpp"
typedef T_EMD_vertex_info<Transition_graph_traits>                    EMD_vertex_info_accessor;


struct Distance_on_Point_dD_for_graph{
  
  typedef double   Distance_number_type;
  
  typedef typename Transition_graph_traits::Graph                  Graph;
  typedef typename boost::graph_traits< Graph >::vertex_descriptor Vertex_descriptor;
  
  Graph& m_g_one;
  Graph& m_g_two;
  
  Distance_on_Point_dD_for_graph(Graph& g_one, Graph& g_two) : m_g_one(g_one), m_g_two(g_two) {}
  
  double operator()(Vertex_descriptor v_one, Vertex_descriptor v_two){
    
    Point_dD a = m_g_one[v_one];
    Point_dD b = m_g_two[v_two];
    
    Squared_distance_dD dist;
    return CGAL::sqrt( dist(a,b) );
  }
};

// IO on graphs
//i===============================================================================
#include <boost/archive/xml_iarchive.hpp>
#include <boost/serialization/list.hpp>
#include <boost/graph/adj_list_serialize.hpp>

// NB: use namespaces instead of prefixing by namespaces, such as
//    void boost::serialization::
namespace boost{
  namespace serialization{
    template <class Archive> 

void    serialize(Archive& ar, Point_dD& p, boost::serialization::version_type flags){

      std::list<double> coords(p.cartesian_begin(), p.cartesian_end());
      ar & boost::serialization::make_nvp("coords", coords);
      p = Point_dD(coords.size(), coords.begin(), coords.end());
    }
  }
}

template<class Graph_type>
void load_graph_archive(std::string ifname,  Graph_type& g)
{
  std::ifstream in(ifname.c_str());
  boost::archive::xml_iarchive* xml_in = new boost::archive::xml_iarchive(in);

  *xml_in >> boost::serialization::make_nvp("graph", g);
  delete xml_in;
  in.close();
}


// Algorithm
//i===============================================================================
// this one embarks the graph in the distance computation
typedef T_Earth_mover_distance<EMD_vertex_info_accessor, Distance_on_Point_dD_for_graph>   EMD_engine;

#include <SBL/CADS/Earth_mover_distance_transportation_plan.hpp>
typedef T_Transportation_plan<EMD_vertex_info_accessor, Distance_on_Point_dD_for_graph>  Transportation_plan;

#include <SBL/CADS/Earth_mover_distance_connectivity_constraints_checker.hpp>
typedef T_Earth_mover_distance_with_connectivity_constraints_checker<Graph, Transportation_plan> Earth_mover_distance_checker;

//================================================================================
// command line
//================================================================================
std::string source_fname = "";
std::string demand_fname = "";

void parse_command_line(int argc, char *argv[])
{
  
  try{
    boost_po::options_description desc("Allowed options");
    desc.add_options()
      ("help,h", "Produce this help message")
      ("source-filename,s", boost_po::value<std::string>(), "Source graph, serialized (boost) xml format")
      ("demand-filename,d", boost_po::value<std::string>(), "Demand graph, serialized (boost) xml format")
      ;
    
    //transfer command line to variable vm
    boost_po::variables_map vm;        
    boost_po::store(boost_po::parse_command_line(argc, argv, desc), vm);
    boost_po::notify(vm); 
    

     //pull back values into static class variables
    if (vm.count("help")) {std::cerr << desc << std::endl; exit(EXIT_FAILURE);}

    if (vm.count("source-filename"))  source_fname = vm["source-filename"].as<std::string>();
    if (vm.count("demand-filename"))  demand_fname = vm["demand-filename"].as<std::string>();
  }
  catch(std::exception& e) {
    std::cerr << "Error: " << e.what() << "\n";
    std::exit(1);
  }
  
}

//================================================================================
// command line
//================================================================================
std::string concat_source_demand_fnames(std::string source_fname, std::string demand_fname)
{
  assert( source_fname != "" );
  assert( demand_fname != "" );

  boost::regex xml_suffix_re("\\.xml"); // regular expression for the region to be removed
  boost::match_results< std::string::const_iterator > matches;
  
  // input xml file
  std::string tmp_source_fn = "";
  if (boost::regex_search(source_fname, matches, xml_suffix_re)){
    boost::filesystem::path dfn(source_fname);
    
    //tmp_source_fn = dfn.filename().string();
    //tmp_source_fn = boost::regex_replace(tmp_source_fn, xml_suffix_re, "");
    tmp_source_fn = dfn.stem().string();
  }

  std::string tmp_demand_fn = "";
  if (boost::regex_search(demand_fname, matches, xml_suffix_re)){
    boost::filesystem::path dfn(demand_fname);
    tmp_demand_fn = dfn.stem().string();
  }

  // prefix is: results-samples
  std::string ofname = tmp_source_fn  + "_" + tmp_demand_fn;
  return ofname;
}



int main(int argc, char *argv[])
{
  // retrieve names for input files
  parse_command_line(argc, argv);
  assert( source_fname != "" && demand_fname != "");
  
  // http://www.boost.org/doc/libs/1_56_0/libs/filesystem/doc/reference.html
  boost::filesystem::path fpath_source(source_fname);
  boost::filesystem::path fpath_demand(demand_fname);

  std::string fname_s = fpath_source.filename().string();
  std::string fname_d = fpath_demand.filename().string();
  std::cout << fname_s << " " << fname_d << "\n\n";

  std::string parent_path_s = fpath_source.parent_path().string();
  std::string parent_path_d = fpath_demand.parent_path().string();
  
  // replacement subs substitution  
  boost::regex xml_suffix_re("\\.xml");
  std::cout << "Input filenames are:" << source_fname << " " << demand_fname << "\n\n";
  std::string pattern = ".xml", repl = ""; 
  std::string str_s = boost::regex_replace(fname_s, xml_suffix_re, repl);
  std::string str_d = boost::regex_replace(fname_d, xml_suffix_re, repl);
  std::string mps_fname = parent_path_s + "/" + str_s + "_" + str_d + ".mps";
  std::cout << mps_fname << "\n\n";
  //exit(0);

  Graph graph_source, graph_demand;
  load_graph_archive(source_fname, graph_source);
  load_graph_archive(demand_fname, graph_demand);

  // machinery to access the data in the graphs
  EMD_vertex_info_accessor info_source, info_demand;
  Distance_on_Point_dD_for_graph dist(graph_source, graph_demand);
  
  info_source.init(&graph_source);
  info_demand.init(&graph_demand);

  // computing and retrieving the plan
  EMD_engine engine(info_source, info_demand, dist);

  // small test
  //std::string ifname = "lp-examples/little.mps";
  //std::string ifname = "LP.mps";
  // 0 for classical version, the reference_flow otherwise
  engine.dump_LP_into_MPS_file(mps_fname, 0.0);
  
  //engine.solve_LP(mps_fname); // cgal; nb: requires integers as coeffs !???
  engine.process_with_lp_solve(mps_fname);

  // checker

  // Earth_mover_distance_checker checker;
  // int size_components = 1;
  Transportation_plan tplan = engine.get_transportation_plan();
  Earth_mover_distance_checker checker(graph_source, graph_demand, tplan);
  
  std::string ofname = concat_source_demand_fnames(source_fname, demand_fname) + ".xml";

  checker.dump_xml_archive(ofname);
  std::ofstream out((ofname + "_emd_engine.xml").c_str());
  boost::archive::xml_oarchive* poa = new boost::archive::xml_oarchive(out);
  *poa << boost::serialization::make_nvp("engine", engine);
  *poa << boost::serialization::make_nvp("connectivity_checker", checker);
  delete poa;
  out.close();
  
  return EXIT_SUCCESS;
}
