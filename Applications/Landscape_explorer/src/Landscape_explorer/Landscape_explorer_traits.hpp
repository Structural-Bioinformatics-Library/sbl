// #include <string>
#include <iostream>
#include <fstream>
#include <stdlib.h>     /* srand, rand */
#include <time.h> 

template <class ExplorationAlgorithm, class ExplorationParameters, class DistanceFunction, class QuencherSample>
class T_Landscape_explorer_traits
{
public:

  typedef ExplorationAlgorithm                             Exploration_algorithm;

  typedef ExplorationParameters                            Exploration_parameters;
  
  typedef DistanceFunction                                 Distance_function;

  typedef QuencherSample                                   Quencher;

  typedef typename Exploration_parameters::Is_lower_sample Is_lower_sample;

  typedef typename ExplorationAlgorithm::FT                FT;

  typedef typename ExplorationAlgorithm::EL_sample_type    EL_sample_type;

  typedef typename ExplorationAlgorithm::EL_sample_rep     EL_sample_rep;
};



