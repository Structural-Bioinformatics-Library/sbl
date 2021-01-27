
// call dulfer-fcazals> ./sbl-ppin-gen-Markov-transition-matrix.exe -g data/ppi.in -s data/source_proteins.in -t data/target_proteins.in
// directory genereated: ppi_source_proteins_target_proteins_0.30

#include <stdlib.h>

#include <iostream>
#include <fstream>

#include <sys/types.h>
#include <dirent.h>
#include <errno.h>
#include <vector>
#include <string>
#include <iterator>


#include <boost/filesystem.hpp>

#include <boost/format.hpp>
#include <boost/regex.hpp>
#include <boost/format.hpp>

#include <filesystem>

#include "Application_manager_Markov_models_blind.hpp"

namespace boost_po = boost::program_options;
namespace boost_fs = boost::filesystem;


//================================================================================
// command line
//================================================================================
void Application_manager_Markov_transition_matrix_blind::parse_command_line(int argc, char *argv[])
{
  
 try{
    boost_po::options_description desc("Allowed options");
    desc.add_options()
      ("help,h", "Produce this help message")
      ("restart_param,r", boost_po::value<double>(), "Rate of restart for the random walk with restart chain generator")
      ("graph,g", boost_po::value<std::string>(), "File for the graph")
	  ("pathways,p", boost_po::value<std::string>(), "Directory for the pathways")
      ("sources,s", boost_po::value<std::string>(), "File for the sources")
      ("targets,t", boost_po::value<std::string>(), "File for the targets")
      ("odir,o", boost_po::value<std::string>(), "Output directory")
  ;

   //transfer command line to variable vm
    boost_po::variables_map vm;        
    boost_po::store(boost_po::parse_command_line(argc, argv, desc), vm);
    boost_po::notify(vm); 
    
    //pull back values into static class variables
    if (vm.count("help")) {std::cerr << desc << std::endl; exit(EXIT_FAILURE);}

    if (vm.count("restart_param")) {m_restart_rate = vm["restart_param"].as<double>();}
    if (vm.count("sources")) {m_sources_filename = vm["sources"].as<std::string>();}
    if (vm.count("targets")) {m_targets_filename = vm["targets"].as<std::string>();}
    if (vm.count("graph")) {m_graph_filename = vm["graph"].as<std::string>();}
	if (vm.count("pathways")) {m_pathways_dir = vm["pathways"].as<std::string>();}
    if (vm.count("odir")) {m_odir = vm["odir"].as<std::string>();}
    


 }
 catch(std::exception& e) {
    std::cerr << "Error: " << e.what() << "\n";
    std::exit(1);
  }
  
}

//================================================================================
// application
//================================================================================
void Application_manager_Markov_transition_matrix_blind::run_application()
{
  // PPIN_analysis ppin; // xfc before renaming
  PPIN_Markov_chain_generator ppin;

  assert( m_graph_filename != "");
  assert( m_pathways_dir != "");
  assert( m_sources_filename != "");
  assert( m_targets_filename != "" );

  boost_fs::path path_g = boost_fs::path(m_graph_filename);
  boost_fs::path path_p = boost_fs::path(m_pathways_dir);
  boost_fs::path path_s = boost_fs::path(m_sources_filename);
  boost_fs::path path_t = boost_fs::path(m_targets_filename);
  
  if (!boost::filesystem::exists( m_graph_filename)) {std::cerr << "Exiting since file does not exits:" << m_graph_filename<<"\n"; exit(0);}
  if (!boost::filesystem::exists( m_pathways_dir )) {std::cerr << "Exiting since directory does not exits:" << m_pathways_dir <<"\n"; exit(0);}
  if (!boost::filesystem::exists( m_sources_filename))  {std::cerr << "Exiting since file does not exits:" << m_sources_filename<<"\n"; exit(0);}
  if (!boost::filesystem::exists( m_targets_filename)) {std::cerr << "Exiting since file does not exits:" << m_targets_filename<<"\n"; exit(0);}
  
  // Assemble the output directory name as a function of the input files
  m_odir += (boost::format("/%s_%s_%s_r%.2f")  
	    % path_g.stem().c_str() % path_s.stem().c_str() % path_t.stem().c_str() % m_restart_rate).str();

  // Create the output directory for this input
  std::cout << "Creating output directory\n" << m_odir << "\n\n";
  filesystem::create_directory(m_odir);

  ppin.run(m_restart_rate, m_odir, m_sources_filename, m_targets_filename, m_graph_filename, m_pathways_dir);

}
