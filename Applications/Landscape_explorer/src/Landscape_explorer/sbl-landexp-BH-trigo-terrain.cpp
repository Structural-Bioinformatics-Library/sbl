//! \sbl_add_program_to_Applications{sbl-landexp-BH-trigo-terrain.exe, Landscape exploration  of an arbitrary complex function using basins hopping algorithm\, with the Euclidean distance, Landscape_explorer}


//2D Models
#include "Example_height_functions.hpp"

//Geometry
#include <CGAL/Cartesian_d.h>
#include <CGAL/Cartesian.h>

//Explorer
#include <SBL/Models/Conformation_traits_vector.hpp>
#include <SBL/Models/Conformation_traits_with_implicit_height.hpp>
#include <SBL/CSB/Real_value_function_minimizer_LBFGS.hpp>
#include "Exploration_algorithm_basins_hopping.hpp"
#include "Exploration_parameters.hpp"
#include "Distance_functions.hpp"

//Workflow
#include "Landscape_explorer_workflow.hpp"
#include "Landscape_explorer_traits.hpp"

typedef  double                                                   FT;

typedef T_Trigo_terrain_function_traits<FT>                       Polynomial_function_traits;

typedef Polynomial_function_traits::Get_height                    Get_height;

typedef Polynomial_function_traits::Get_gradient                  Get_gradient;

typedef std::vector<FT> Conformation;
typedef SBL::Models::T_Conformation_with_implicit_height
<Conformation, Get_height>                                       EL_sample_type;
typedef SBL::Models::T_Conformation_traits<EL_sample_type>       EL_sample_traits;

typedef T_Euclidean_distance<EL_sample_type, FT>                  Distance;

//Quench a 2D point
typedef SBL::CSB::T_Real_value_function_minimizer_LBFGS
<EL_sample_type, Get_height, Get_gradient>                        Quencher;

//Generation of a random 2D point
class Sample_random_generator
{
  boost::mt19937 rng;
  boost::uniform_real<>  distribution;
  boost::variate_generator<boost::mt19937, boost::uniform_real<> > dice;
public:
  Sample_random_generator()
    : rng(std::time(NULL)),
      distribution(boost::uniform_real<>(-100,100)),
      dice(boost::variate_generator<boost::mt19937, boost::uniform_real<> >(rng, distribution))
  {
  }
  inline EL_sample_type operator()(void)
  {
    std::vector<FT> coords;
    for(unsigned i = 0; i < Polynomial_function_traits::dimension; i++ ) { 
      coords.push_back(dice());
    }
    EL_sample_type c;
    EL_sample_traits::build(coords.size(), coords.begin(), coords.end(), c);
    return c;
  }
};

//Base parameters used for exploring
typedef T_Exploration_parameters_default<FT, Distance>             Exploration_parameters_base;

//Base selector for algorithm basins hopping
typedef T_Sample_selector_for_BH
<EL_sample_type, Sample_random_generator>                          Sample_selector;

typedef T_Sample_extender_for_BH<EL_sample_type, Quencher>                Sample_extender;

//Base data structure for algorithm basins hopping
typedef T_Exploration_algorithm_basins_hopping<EL_sample_type,
					       Sample_selector,
					       Sample_extender>              Exploration_algorithm;

typedef T_Exploration_parameters_with_reinit
<Exploration_parameters_base>                                      Exploration_parameters;  

typedef T_Landscape_explorer_traits<Exploration_algorithm,
				    Exploration_parameters,
				    Distance,
				    Quencher>                             Traits;
typedef T_Landscape_explorer_workflow<Traits>                             Workflow;

int main(int argc, char *argv[])
{
  Workflow workflow("sbl-landexp-BH-trigo-terrain", "This explorer is designed for an arbitrary complex function using basins hopping algorithm, with the Euclidean distance.");
  workflow.start(argc, argv);
  return 0;
}
