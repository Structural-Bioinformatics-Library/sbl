#ifndef _APPLI_MANAGER_BLIND_H_
#define _APPLI_MANAGER_BLIND_H_

#include <boost/program_options.hpp>
#include <cstdlib>
#include <stdio.h>
#include <iostream>

#include <list>
#include <vector>
#include <string>


#include "Graph_for_PPIN.hpp"
#include "PPIN_analysis.hpp"

using namespace boost;

class Application_manager_blind{

protected:
  // We plug the graph type into the class T_PPIN_analysis
  typedef T_PPIN_analysis<Graph_type> PPIN_analysis;

protected:
  double m_restart_rate = 0.3;
  
public:

  Application_manager_blind() {}
  ~Application_manager_blind() {}

  void parse_command_line(int argc, char*argv[]);
  
  void run_application();
};

#endif
