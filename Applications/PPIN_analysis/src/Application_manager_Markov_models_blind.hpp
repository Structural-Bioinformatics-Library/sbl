#ifndef _APPLI_MANAGER_BLIND_MARKOV_TRANSITION_MATRIX_H_
#define _APPLI_MANAGER_BLIND_MARKOV_TRANSITION_MATRIX_H_

#include <boost/program_options.hpp>
#include <cstdlib>
#include <stdio.h>
#include <iostream>

#include <list>
#include <vector>
#include <string>


#include "Graph_for_PPIN.hpp"
#include "PPIN_Markov_chain_generator.hpp"

using namespace boost;

class Application_manager_Markov_transition_matrix_blind{

protected:
  // We plug the graph type into the class T_PPIN_Markov_chain_generator
  typedef T_PPIN_Markov_chain_generator<Graph_type> PPIN_Markov_chain_generator;

protected:
  double m_restart_rate = 0.3;
  std::string m_graph_filename = "";
  std::string m_pathways_dir = "";
  std::string m_sources_filename = "";
  std::string m_targets_filename = "";
  
  std::string m_odir = ""; // output directory
public:

  Application_manager_Markov_transition_matrix_blind() {}
  ~Application_manager_Markov_transition_matrix_blind() {}

  void parse_command_line(int argc, char*argv[]);
  
  void run_application();
};

#endif
