#include <boost/format.hpp>
#include <boost/regex.hpp>
#include <string>

#include <iostream>
#include <fstream>


#include "Application_manager_Markov_transition_matrix_blind.hpp"

using namespace boost;


namespace boost_po = boost::program_options;

using namespace boost;
int main(int argc, char *argv[])
{
  Application_manager_Markov_transition_matrix_blind app;
  
  app.parse_command_line(argc, argv);
  app.run_application();
  
  return EXIT_SUCCESS;
}
 

