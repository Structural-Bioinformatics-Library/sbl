
#include <iostream>
#include <fstream>

#include <sys/types.h>
#include <dirent.h>
#include <errno.h>
#include <vector>
#include <string>
#include <iterator>

#include <boost/format.hpp>
#include <boost/regex.hpp>
#include <boost/format.hpp>

#include "Application_manager_Markov_transition_matrix_blind.hpp"

namespace boost_po = boost::program_options;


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
      ("sources,s", boost_po::value<std::string>(), "File for the sources")
      ("targets,t", boost_po::value<std::string>(), "File for the targets")
  ;

   //transfer command line to variable vm
    boost_po::variables_map vm;        
    boost_po::store(boost_po::parse_command_line(argc, argv, desc), vm);
    boost_po::notify(vm); 
    
    //pull back values into static class variables
    if (vm.count("help")) {std::cerr << desc << std::endl; exit(EXIT_FAILURE);}

    if (vm.count("restart_param")) {
      m_restart_rate = vm["restart_param"].as<double>();
      std::cerr << "Restart rate:\t" << m_restart_rate << "\n";
    }
    if (vm.count("sources")) {m_sources_filename = vm["sources"].as<std::string>();}
    if (vm.count("targets")) {m_targets_filename = vm["targets"].as<std::string>();}
    if (vm.count("graph")) {m_graph_filename = vm["graph"].as<std::string>();}
    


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
  PPIN_analysis ppin;

  // fc begin
  assert( m_graph_filename != "");
  assert( m_sources_filename != "");
  assert( m_targets_filename != "" );

  m_odir = (boost::format("%s_%s_%s_%.2f")  % 
    m_graph_filename% m_sources_filename % m_targets_filename % m_restart_rate).str();
  
  // the command to create the directory
  std::string cmd =  (boost::format("mkdir %s") % m_odir).str();
  std::cout << "cmd:" << cmd << "\n";
  // todo: fork system system(cmd);
  // fc end

  ppin.run(m_restart_rate);

}
