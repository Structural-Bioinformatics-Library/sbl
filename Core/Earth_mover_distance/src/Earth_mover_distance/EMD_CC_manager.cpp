#include <SBL/IO/Transition_graph_serialize.hpp>

#include <boost/program_options.hpp>
#include <cstdlib>
#include <stdio.h>
#include <iostream>


#include <iostream>
#include <fstream>

#include <sys/types.h>
#include <dirent.h>
#include <errno.h>
#include <vector>
#include <string>
#include <iterator>

#include <boost/filesystem.hpp>
#include <boost/graph/graphviz.hpp>

#include "EMD_CC_manager.hpp"

namespace boost_po = boost::program_options;


//================================================================================
// command line
//================================================================================
void Application_manager_greedy::parse_command_line(int argc, char *argv[])
{
  
  try{
    boost_po::options_description desc("Allowed options");
    desc.add_options()
      ("help,h", "Produce this help message")
      ("example-graph,g", boost_po::value<std::string>(), "Examples graphs built in main memory: one (easy) or two (harder)")
      ("source-filename,s", boost_po::value<std::string>(), "Source graph, serialized (boost) xml format")
      ("demand-filename,d", boost_po::value<std::string>(), "Demand graph, serialized (boost) xml format")

      ("algorithm,a", boost_po::value<std::string>()->default_value("reg"), "Algorithm: reg (ie regular) or star.")
      ("edge-selection,e", boost_po::value<std::string>()->default_value("one"), "Edge selection: one or two.")
      ("recursion-mode,r", boost_po::value<std::string>()->default_value("two"), "One or two -- default is two")
      ;
    
    //transfer command line to variable vm
    boost_po::variables_map vm;        
    boost_po::store(boost_po::parse_command_line(argc, argv, desc), vm);
    boost_po::notify(vm); 
    

     //pull back values into static class variables
    if (vm.count("help")) {std::cerr << desc << std::endl; exit(EXIT_FAILURE);}

    if (vm.count("example-graph"))    this->example_graph = vm["example-graph"].as<std::string>();
    if (vm.count("source-filename"))  this->source_fname = vm["source-filename"].as<std::string>();
    if (vm.count("demand-filename"))  this->demand_fname = vm["demand-filename"].as<std::string>();
    
    if (vm.count("algorithm")){
      std::string tmp = vm["algorithm"].as<std::string>();
      this->algo_type = (tmp == "reg") ? AT_regular : AT_star;
      std::cerr << algo_type << " " << AT_regular;
    }

    if (vm.count("edge-selection")){
      std::string tmp = vm["edge-selection"].as<std::string>();
      this->est = (tmp == "one") ? ESS_one : ESS_two;
    }
    
    if (vm.count("recursion-mode")) {
      std::string tmp =   vm["recursion-mode"].as<std::string>();
      this->recursion_mode = (tmp == "one") ? RM_one : RM_two;
    }

    // make sure options have been passed
    if(! vm.count("edge-selection")){cerr << "Provide an edge selection strategy\n"; exit(1);}
    if(! vm.count("algorithm"))     {cerr << "Provide an algorithm type\n"; exit(1);}
    
  }
  catch(std::exception& e) {
    std::cerr << "Error: " << e.what() << "\n";
    std::exit(1);
  }
  
}


//================================================================================
// Examples 1D
//================================================================================

void Application_manager_greedy::
graphs_example1(Transition_graph& g_source, Transition_graph& g_demand)
{
  std::vector<double> pos; pos.resize(1);
  Point_dD fake(1, pos.begin(), pos.end());  
  
  int s_n = 8;
  double s_positions[] = {29, 23, 16, 24, 30, 22, 17, 12};
  double s_masses[]    = {100, 127, 122, 126, 168, 116, 176, 751};
  std::vector<Transition_graph_minimum> source_vertices; source_vertices.resize(s_n);

  for(int i = 0; i<s_n; i++){
    pos[0] = s_positions[i];
    Point_dD one(1, pos.begin(), pos.end());
    source_vertices[i] = Transition_graph_traits::add_minimum(one, g_source);
    Transition_graph_traits::set_weight(g_source, source_vertices[i], s_masses[i]);
  }

  Transition_graph_traits::add_transition_state(source_vertices[0], source_vertices[1], fake, g_source);
  Transition_graph_traits::add_transition_state(source_vertices[0], source_vertices[2], fake, g_source);
  Transition_graph_traits::add_transition_state(source_vertices[1], source_vertices[3], fake, g_source);
  Transition_graph_traits::add_transition_state(source_vertices[1], source_vertices[4], fake, g_source);
  Transition_graph_traits::add_transition_state(source_vertices[4], source_vertices[5], fake, g_source);
  Transition_graph_traits::add_transition_state(source_vertices[6], source_vertices[2], fake, g_source); 
  Transition_graph_traits::add_transition_state(source_vertices[6], source_vertices[4], fake, g_source);
  Transition_graph_traits::add_transition_state(source_vertices[7], source_vertices[0], fake, g_source);
  Transition_graph_traits::add_transition_state(source_vertices[7], source_vertices[1], fake, g_source);
  Transition_graph_traits::add_transition_state(source_vertices[7], source_vertices[2], fake, g_source);
  Transition_graph_traits::add_transition_state(source_vertices[7], source_vertices[3], fake, g_source);
  Transition_graph_traits::add_transition_state(source_vertices[7], source_vertices[4], fake, g_source);
  Transition_graph_traits::add_transition_state(source_vertices[7], source_vertices[5], fake, g_source);
  Transition_graph_traits::add_transition_state(source_vertices[7], source_vertices[6], fake, g_source);

  // graph of demands
  int d_n = 6;
  double d_positions[] = {18, 5, 8, 22, 17, 12};
  double d_masses[]    = {92, 135, 121, 114, 211, 170};
  std::vector<Transition_graph_minimum> demand_vertices; demand_vertices.resize(d_n);

  // set index pos mass  
  for(int i = 0; i<d_n; i++){
    pos[0] = d_positions[i];
    Point_dD one(1, pos.begin(), pos.end());
    demand_vertices[i] = Transition_graph_traits::add_minimum(one, g_demand);
    Transition_graph_traits::set_weight(g_demand, demand_vertices[i], d_masses[i]);
  }
  
  Transition_graph_traits::add_transition_state(demand_vertices[0], demand_vertices[1], fake, g_demand);
  Transition_graph_traits::add_transition_state(demand_vertices[0], demand_vertices[4], fake, g_demand);
  Transition_graph_traits::add_transition_state(demand_vertices[0], demand_vertices[3], fake, g_demand);
  Transition_graph_traits::add_transition_state(demand_vertices[1], demand_vertices[4], fake, g_demand);
  Transition_graph_traits::add_transition_state(demand_vertices[2], demand_vertices[3], fake, g_demand);
  Transition_graph_traits::add_transition_state(demand_vertices[3], demand_vertices[4], fake, g_demand);
  Transition_graph_traits::add_transition_state(demand_vertices[5], demand_vertices[1], fake, g_demand);
  Transition_graph_traits::add_transition_state(demand_vertices[5], demand_vertices[3], fake, g_demand);
}

void Application_manager_greedy::graphs_example2(Transition_graph& g_source, Transition_graph& g_demand)
{
  // vector of 1 coordinate used to fill the Point_d of the representation
  std::vector<double> pos; pos.resize(1);
  Point_dD fake(1, pos.begin(), pos.end());  
  
  // EXAMPLE 2
  int num_vertices = 35;
  int pasPourAretes = 15; // environ le degre moyen d'un sommet (source ou demande)
  int moduloPourPos = 12; // borne superieure / 2 pour pos
  
  int moduloPourSources = 20; // borne superieure pour production
  int moduloPourDemandes = 12; // borne superieure pour demande
  
  // source graph
  std::vector<Transition_graph_minimum> source_vertices; source_vertices.resize(num_vertices);
  for(int i = 0 ; i < num_vertices ; i++) {
    pos[0] = i%moduloPourPos+0.0;
    Point_dD one(1, pos.begin(), pos.end());
    source_vertices[i] = Transition_graph_traits::add_minimum(one, g_source);
    Transition_graph_traits::set_weight(g_source, source_vertices[i], i%moduloPourSources+0.0);
  }
  
  // demand graph
  std::vector<Transition_graph_minimum> demand_vertices; demand_vertices.resize(num_vertices);
  for(int j = 0 ; j < num_vertices ; j++) {
    pos[0] = moduloPourPos+j%moduloPourPos+0.0;
    Point_dD one(1, pos.begin(), pos.end());
    demand_vertices[j] = Transition_graph_traits::add_minimum(one, g_demand);
    Transition_graph_traits::set_weight(g_demand, demand_vertices[j], j%moduloPourDemandes+0.0);
  }
  
  // edges of the source graph
  Transition_graph_vertex v1, v2;
  for(int i1 = 0; i1 < num_vertices; i1++){
    v1 = source_vertices[i1];
    for(int i2 = 0; i2 < num_vertices; i2++){
      v2 = source_vertices[i2];
      if(i1 + 1 <= i2 && i2 <= i1 + pasPourAretes) {
	Transition_graph_traits::add_transition_state(v1, v2, fake, g_source);
      }
    }
  }

  // edges of the demand graph
  for(int i1 = 0; i1 < num_vertices; i1++){
    v1 = demand_vertices[i1];
    for(int i2 = 0; i2 < num_vertices; i2++){
      v2 = demand_vertices[i2];
      if(i1 + 1 <= i2 && i2 <= i1 + pasPourAretes) {
	Transition_graph_traits::add_transition_state(v1, v2, fake, g_demand);
      }
    }
  }
}

std::string Application_manager_greedy::concat_source_demand_fnames(EMD_CC_engine& engine)
  // dump the results into an xml archive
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

void Application_manager_greedy::dump_xml_archive(EMD_CC_engine& engine)
  // dump the results into an xml archive
{
  std::string ofname = concat_source_demand_fnames(engine)  + ".xml";
  std::ofstream out(ofname.c_str());
  boost::archive::xml_oarchive* poa = new boost::archive::xml_oarchive(out);
    // write class instance to archive
  
  *poa << boost::serialization::make_nvp("engine", engine);

  engine.dump_transportation_plan();
  
  delete poa;
    // archive and stream closed when destructors are called
}


//================================================================================
// Main application
//================================================================================
void Application_manager_greedy::run_application()
{
  bool data_ready = false;
  
  EMD_CC_engine engine;
  
  // example 1: built in main memory
  if (example_graph == "one"){
    graphs_example1(engine.get_graph_source(), engine.get_graph_demand());
    
    engine.dump_source_graph("example1_source.xml"); 
    engine.dump_demand_graph("example1_demand.xml");
    
    data_ready = true;
    source_fname = "example1_source.xml";  demand_fname = "example1_demand.xml";
    engine.set_fname_source(source_fname); engine.set_fname_source(demand_fname);
  }
  // example 2: built in main memory
  else if (example_graph == "two"){
    graphs_example2(engine.get_graph_source(), engine.get_graph_demand());
    
    engine.dump_source_graph("example2_source.xml"); 
    engine.dump_demand_graph("example2_demand.xml");
    
    data_ready = true;
    source_fname = "example2_source.xml";  demand_fname = "example2_demand.xml";
    engine.set_fname_source(source_fname); engine.set_fname_source(demand_fname);
  }
  // graphs read from files
  else if (source_fname != "" && demand_fname != ""){
    engine.load_source_graph(source_fname);  engine.set_fname_source(source_fname);
    engine.load_demand_graph(demand_fname);  engine.set_fname_demand(demand_fname);
    data_ready = true;
  }

  if (!data_ready){cerr << "No source / demand graphs specified, exiting"; exit(0);}
  engine.run_greedy_main(this->algo_type, this->est, this->recursion_mode);
  
  dump_xml_archive(engine);
  
  // xfc:broken
  /*
  std::string ofname = concat_source_demand_fnames(engine);
  TP_vmd_visu vmd(engine.get_graph_source(), engine.get_graph_demand(), engine.get_transportation_plan(), ofname);
  */
}

