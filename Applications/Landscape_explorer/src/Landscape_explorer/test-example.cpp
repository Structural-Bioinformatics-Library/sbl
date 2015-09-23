//Geometry
#include <CGAL/Cartesian_d.h>
#include <CGAL/Cartesian.h>
#include <SBL/Models/Elevated_sample_with_implicit_height.hpp>
#include <SBL/Models/Sample_manipulators.hpp>
#include "Landscape_explorer_basins_hopping.hpp"
#include "Landscape_explorer_parameters.hpp"
#include "Landscape_explorer_distances.hpp"
#include "Sample_quencher.hpp"
#include <SBL/Models/Sample_as_point_d.hpp>

#include "Example_height_functions.hpp"

#include "Landscape_explorer_workflow.hpp"
#include "Landscape_explorer_traits.hpp"

typedef double                                                    FT;

typedef CGAL::Cartesian_d<FT>                                     K;

typedef SBL::Models::T_Sample_as_point_d<FT>                      Sample_type;

typedef T_Himmelblau_function_traits<FT>                          Polynomial_function_traits;

typedef Polynomial_function_traits::Get_height                    Get_height;

typedef Polynomial_function_traits::Get_gradient                  Get_gradient;

typedef SBL::Models::T_Elevated_sample_with_implicit_height
<Get_height, Sample_type>                         EL_sample_type;

typedef T_Sample_quencher<EL_sample_type,
			  Get_height, Get_gradient>               Quencher;

class Is_lower_sample
{
public:
  inline bool operator()(EL_sample_type* p, EL_sample_type* q)const
  {
    return p->get_height() < q->get_height();
  }
};

typedef T_Landscape_explorer_basins_hopping<EL_sample_type,
					    Quencher>             Sampled_landscape_data_structure;

//typedef T_Landscape_explorer_parameters_default<FT>               Landscape_explorer_parameters;
//typedef T_Landscape_explorer_parameters_with_reinit<FT>           Landscape_explorer_parameters;
typedef T_Landscape_explorer_parameters_with_memory<FT,
						    Sampled_landscape_data_structure::EL_sample_rep>  Landscape_explorer_parameters;
  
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
    return EL_sample_type(coords.size(), coords.begin(), coords.end());
  }
};

typedef T_Euclidean_distance<EL_sample_type, FT>            Distance;

typedef SBL::Models::T_Sample_extender_for_molecules
<Sampled_landscape_data_structure,
 Landscape_explorer_parameters, Distance>                   Sample_extender;

typedef T_Landscape_explorer_traits<Sampled_landscape_data_structure,
				    Landscape_explorer_parameters,
				    Sample_extender,
				    Is_lower_sample>                  Traits;
typedef T_Landscape_explorer_workflow<Traits>                         Workflow;

int main(int argc, char *argv[])
{
  Workflow workflow("landscape-explorer", "Explorer bla bla bla");
  workflow.start(argc, argv);
  return 0;
}
