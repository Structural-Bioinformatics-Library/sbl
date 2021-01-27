// Example that reads a Markov chains from files then outputs them
// to other files: either as whole Markov chains, either only their generators.
//
// Usage: example4
//

// Include necessary header files to use marmoteCore and other functonalities.
#include <markovChain/markov_chain.h>
#include <Distribution/discrete_distribution.h>
#include <transitionStructure/sparse_matrix.h>

#include <stdlib.h>
#include <iostream>
#include <sstream>
#include <algorithm>

#include<limits>
#include<fstream>

#include "Application_manager_hit_probabilities_blind.hpp"





using namespace boost;


namespace boost_po = boost::program_options;

using namespace boost;
int main(int argc, char *argv[])
{
  Application_manager_hit_vectors_blind app;
  
  app.parse_command_line(argc, argv);
  app.run_application();
  
  return EXIT_SUCCESS;
}
 
