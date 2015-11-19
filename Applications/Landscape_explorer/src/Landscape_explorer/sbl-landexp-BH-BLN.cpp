//! \sbl_add_program_to_Applications{sbl-landexp-hybrid-BH-TRRT-BLN.exe, Landscape exploration of BLN69 using basins hopping algorithm\, with the lRMSD, Landscape_explorer}

//! Allows atomic moveset in the class T_Sample_extender_module
#define IS_SAMPLE_MOLECULE

//BLN69 Model
#include <BLN/BLN_energy_evaluator.hpp>
#include <BLN/BLN_gradient_evaluator.hpp>
#include <BLN/BLN_toolbox.hpp>
#include <SBL/Models/BLN_conformation.hpp>

//Geometry
#include <CGAL/Cartesian_d.h>
#include <CGAL/Cartesian.h>

//Explorer
#include <SBL/Models/Elevated_sample_with_implicit_height.hpp>
#include <SBL/CSB/Real_value_function_minimizer.hpp>
#include "Exploration_algorithm_basins_hopping.hpp"
#include "Exploration_parameters.hpp"
#include "Distance_functions.hpp"

//Workflow
#include "Landscape_explorer_workflow.hpp"
#include "Landscape_explorer_traits.hpp"

typedef double                                                    FT;
typedef CGAL::Cartesian_d<FT>                                     K;
typedef T_BLN_conformation<K>                                     Sample_type;
typedef SBL::Models::T_Elevated_sample_with_implicit_height
<T_BLN_energy_evaluator<FT>, Sample_type>                         EL_sample_type;

//typedef T_Lrmsd_distance<EL_sample_type, FT>                      Distance;
typedef T_Euclidean_distance<EL_sample_type, FT>                  Distance;

//Quench a conformation of BLN69
typedef SBL::CSB::T_Real_value_function_minimizer
<EL_sample_type,
 T_BLN_energy_evaluator<FT>,
 T_BLN_gradient_evaluator<FT> >                                   Quencher;

//Generation of a random conformation of BLN69
class Sample_random_generator
{
public:
  inline EL_sample_type operator()(void)const
  {
    BLN_toolbox bln_toolbox;
    // cartesian coords
    double q[BLN_DIMENSION];
    // internal coords
    double myga_ic[BLN_DIMENSION];
      
    bln_toolbox.get_randombln(myga_ic, q);
    std::vector<FT> coords;
    for(unsigned i = 0; i < BLN_DIMENSION; i++ ) { 
      coords.push_back(q[i]);
    }
    return EL_sample_type(coords.size(), coords.begin(), coords.end());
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
  Workflow workflow("sbl-landexp-BH-BLN", "This explorer is designed for BLN69 using basins hopping algorithm, with the lRMSD.");
  workflow.start(argc, argv);
  return 0;
}
