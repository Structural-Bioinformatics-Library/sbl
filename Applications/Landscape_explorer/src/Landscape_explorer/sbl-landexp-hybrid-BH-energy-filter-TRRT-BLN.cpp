//! \sbl_add_program_to_Applications{sbl-landexp-hybrid-BH-TRRT-BLN-filter.exe, Landscape exploration of BLN69 using hybrid algorithm with basins hopping and TTRT with quench\, with the lRMSD\, and additional filters on energy, Landscape_explorer}

//! Allows atomic moveset in the class T_Sample_extender_module
#define IS_SAMPLE_MOLECULE

//BLN69 Model
#include "BLN69_traits.hpp"

//Geometry
#include <CGAL/Cartesian_d.h>
#include <CGAL/Cartesian.h>

#include <SBL/GT/ANN_metric_space_proximity_tree.hpp>
#include <SBL/GT/ANN_meta.hpp>

//Explorer
#include <SBL/CSB/Conformation_traits_with_implicit_height.hpp>
#include <SBL/CSB/Real_value_function_minimizer_LBFGS.hpp>
//#include <SBL/CSB/Real_value_function_minimizer_Ipopt.hpp>
#include "Exploration_algorithm_basins_hopping_with_energy_filter.hpp"
#include "Exploration_algorithm_basins_hopping_hybridized.hpp"
#include "Exploration_algorithm_TRRT.hpp"
#include "Exploration_parameters.hpp"
#include "Distance_functions.hpp"

//Workflow
#include "Landscape_explorer_workflow.hpp"
#include "Landscape_explorer_traits.hpp"

std::vector<BLN69_traits::Covalent_structure>* BLN69_traits::Energy_evaluator::s_S = new std::vector<BLN69_traits::Covalent_structure>(1);
std::vector<BLN69_traits::Covalent_structure>* BLN69_traits::Gradient_evaluator::s_S = new std::vector<BLN69_traits::Covalent_structure>(1);

typedef BLN69_traits::K                                           K;
typedef K::FT                                                     FT;
typedef BLN69_traits::Conformation                                Sample_type;

typedef SBL::CSB::T_Conformation_with_implicit_height
<BLN69_traits::Conformation, BLN69_traits::Energy_evaluator> EL_sample_type;
typedef SBL::CSB::T_Conformation_traits
<EL_sample_type>                                             EL_sample_traits;

//typedef T_Lrmsd_distance<EL_sample_type, FT>                      Distance;
typedef T_Euclidean_distance<EL_sample_type, FT>                  Distance;

//Quench a conformation of BLN69
typedef SBL::CSB::T_Real_value_function_minimizer_LBFGS
//typedef SBL::CSB::T_Real_value_function_minimizer_Ipopt
<EL_sample_type, 
 BLN69_traits::Energy_evaluator,
 BLN69_traits::Gradient_evaluator>                                              Quencher;

//Generation of a random conformation of BLN69
typedef BLN69_traits::T_BLN69_random_generator<EL_sample_type> Sample_random_generator;

//Base parameters used for exploring
typedef T_Exploration_parameters_default<FT, Distance>             Exploration_parameters_base;

//Selector hybridizing basins hopping selections with TRRT selections
typedef SBL::GT::T_ANN_metric_space_proximity_tree<Distance>            ANN_proximity_tree;
typedef SBL::GT::T_ANN_meta
<ANN_proximity_tree, Exploration_parameters_base::Is_lower_sample> Search_engine;

typedef T_Sample_selector_for_BH_with_energy_filter
<EL_sample_type, Sample_random_generator,
 Exploration_parameters_base::Is_lower_sample>                            Sample_selector_main;
typedef T_Sample_selector_for_TRRT<EL_sample_type,
				   Sample_random_generator,
				   Search_engine>                         Sample_selector_hybridizer;
typedef T_Sample_selector_hybrid_for_BH<Sample_selector_main,
					Sample_selector_hybridizer>       Sample_selector;

typedef T_Sample_extender_for_BH_with_energy_filter
<EL_sample_type, Quencher>                                                Sample_extender;


//Base data structure for algorithm basins hopping
typedef T_Exploration_algorithm_basins_hopping<EL_sample_type,
					       Sample_selector,
					       Sample_extender>           Exploration_algorithm;

//Advanced parameters used for exploring (requirement of a map from
//sample types to sample reps for finding the nearest neighbor in the
//explorer data structure)
typedef T_Exploration_parameters_with_sample_map
<Exploration_parameters_base,
 EL_sample_type, Exploration_algorithm::EL_sample_rep>                    Exploration_parameters_with_sample_map;  
typedef T_Exploration_parameters_with_reinit
<Exploration_parameters_with_sample_map>                                  Exploration_parameters;  


typedef T_Landscape_explorer_traits<Exploration_algorithm,
				    Exploration_parameters,
				    Distance,
				    Quencher>                             Traits;
typedef T_Landscape_explorer_workflow<Traits>                             Workflow;

int main(int argc, char *argv[])
{
  Workflow workflow("sbl-landexp-hybrid-BH-energy-filter-TRRT-BLN", "This explorer is designed for BLN69 using hybrid algorithm with basins hopping and TRRT algorithm, with the lRMSD, and additional filters on energy.");
  workflow.m_workflow.add_loader<BLN69_traits::Potential_energy_parameters_loader>("Force Field Parameters");
  
  workflow.m_workflow.parse_command_line(argc, argv);
  

  //To do so, get the index of the params loader (the last one), load it, then
  //load all other ones.
  workflow.m_workflow.load(workflow.m_workflow.get_number_of_loaders() - 1);

  BLN69_traits::Covalent_structure_base* S = new BLN69_traits::Covalent_structure_base();
  BLN69_traits::Covalent_structure_builder()(*S);
  std::vector<BLN69_traits::Covalent_structure> Ss_optim(1);  // the energy takes a vector of covalent structures
  BLN69_traits::Covalent_structure* S_optim = &Ss_optim[0];
  BLN69_traits::Build_structure_parameters()(*S, *S_optim);
  BLN69_traits::Energy_evaluator::s_S = &Ss_optim;
  BLN69_traits::Gradient_evaluator::s_S = &Ss_optim;
  
  for(std::size_t i = 0; i+1 < workflow.m_workflow.get_number_of_loaders(); i++)
    workflow.m_workflow.load(i);
  
  workflow.initialize();
  workflow.m_workflow.start();

  delete S;
  return 0;
}
