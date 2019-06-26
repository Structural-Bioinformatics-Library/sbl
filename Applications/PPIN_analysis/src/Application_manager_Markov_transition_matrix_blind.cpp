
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

  ppin.run(m_restart_rate);

}
