#ifndef _APPLI_MANAGER_BLIND_H_
#define _APPLI_MANAGER_BLIND_H_

#include <boost/program_options.hpp>
#include <cstdlib>
#include <stdio.h>
#include <iostream>

class Application_manager_blind{
private:
  boost::program_options::variables_map vm;
public:
  Application_manager_blind() {}

  ~Application_manager_blind() {}

  //read command line
  void parse_command_line(int argc, char*argv[]);
  
  //run the application
  void run_application();
};

#endif
