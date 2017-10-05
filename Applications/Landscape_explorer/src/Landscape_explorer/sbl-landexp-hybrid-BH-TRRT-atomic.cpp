//! \sbl_add_program_to_Applications{sbl-landexp-hybrid-BH-TRRT-atomic.exe, Landscape exploration of small peptides over atomic force fields using basins hopping / TRRT hybrid algorithm\, with the lRMSD, Landscape_explorer}

//! Allows atomic moveset in the class T_Sample_extender_module and
//! VMD output in the class T_Record_new_sample_module
#define IS_SAMPLE_MOLECULE

#include "Force_field_switch_traits.hpp"
#include "Force_field_atomic_traits.hpp"

#include <SBL/GT/ANN_metric_space_proximity_tree.hpp>
#include <SBL/GT/ANN_meta.hpp>


//Explorer
#include <SBL/CSB/Real_value_function_minimizer_LBFGS.hpp>
//#include <SBL/CSB/Real_value_function_minimizer_Ipopt.hpp>
#include "Exploration_algorithm_basins_hopping.hpp"
#include "Exploration_algorithm_basins_hopping_hybridized.hpp"
#include "Exploration_algorithm_TRRT.hpp"
#include "Exploration_parameters.hpp"
#include "Distance_functions.hpp"

//Workflow
#include "Landscape_explorer_workflow.hpp"
#include "Landscape_explorer_traits.hpp"

//!\cond INTERNAL_PUBLIC_METHODS
template < template <typename CS, typename C, typename PEP> typename TForceFieldFunctionTraits>
typename T_Force_field_atomic_traits<TForceFieldFunctionTraits>::Covalent_structure*
T_Force_field_atomic_traits<TForceFieldFunctionTraits>::Energy_evaluator::s_SE = NULL;
template < template <typename CS, typename C, typename PEP> typename TForceFieldFunctionTraits>
typename T_Force_field_atomic_traits<TForceFieldFunctionTraits>::Covalent_structure*
T_Force_field_atomic_traits<TForceFieldFunctionTraits>::Gradient_evaluator::s_SG = NULL;
template <typename CS, typename C, typename PEP>
std::string T_Force_field_switch_traits<CS, C, PEP>::s_force_field = "amber";
//!\endcond


typedef T_Force_field_atomic_traits<T_Force_field_switch_traits> FF_traits;
typedef FF_traits::K                                             K;
typedef K::FT                                                    FT;
typedef FF_traits::Conformation                                  Sample_type;


typedef FF_traits::Energy_evaluator                            Energy_evaluator;
typedef FF_traits::Gradient_evaluator                          Gradient_evaluator;

//This covalent structure has to be initialized properly.

typedef SBL::Models::T_Conformation_with_implicit_height
<Sample_type, Energy_evaluator>             EL_sample_type;
typedef SBL::Models::T_Conformation_traits
<EL_sample_type>             EL_sample_traits;

typedef T_Lrmsd_distance<EL_sample_type, FT>                      Distance;
//typedef T_Euclidean_distance<EL_sample_type, FT>                  Distance;

//Quench a conformation of FF
typedef SBL::CSB::T_Real_value_function_minimizer_LBFGS
//typedef SBL::CSB::T_Real_value_function_minimizer_Ipopt
<EL_sample_type,
 Energy_evaluator,
 Gradient_evaluator>                                             Quencher;

//Generation of a random conformation
typedef FF_traits::T_Conformation_random_generator<EL_sample_type>   Sample_random_generator;

//Base parameters used for exploring
typedef T_Exploration_parameters_default<FT, Distance>           Exploration_parameters_base;

//Selector hybridizing basins hopping selections with TRRT selections
typedef SBL::GT::T_ANN_metric_space_proximity_tree<Distance>            ANN_proximity_tree;
typedef SBL::GT::T_ANN_meta
<ANN_proximity_tree, Exploration_parameters_base::Is_lower_sample> Search_engine;

typedef T_Sample_selector_for_BH
<EL_sample_type, Sample_random_generator>                                Sample_selector_main;
typedef T_Sample_selector_for_TRRT<EL_sample_type,
				   Sample_random_generator,
				   Search_engine>                         Sample_selector_hybridizer;
typedef T_Sample_selector_hybrid_for_BH<Sample_selector_main,
					Sample_selector_hybridizer>       Sample_selector;

typedef T_Sample_extender_for_BH<EL_sample_type, Quencher>                Sample_extender;

//Base data structure for algorithm basins hopping
typedef T_Exploration_algorithm_basins_hopping<EL_sample_type,
					       Sample_selector,
					       Sample_extender>  Exploration_algorithm;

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
				    Quencher>                   Traits;
typedef T_Landscape_explorer_workflow<Traits>                   Workflow;

int main(int argc, char *argv[])
{
  Workflow workflow("sbl-landexp-hybrid-BH-TRRT-atomic", "This explorer is designed for FF force field using basins hopping / TRRT hybrid algorithm, with the lRMSD.");
  workflow.m_workflow.add_loader<FF_traits::Potential_energy_parameters_loader>("Force Field Parameters");
    
  FF_traits::Covalent_structure_loader* cs_loader = workflow.m_workflow.add_loader<FF_traits::Covalent_structure_loader>("Covalent Structure");

  workflow.m_workflow.init_options();
  FF_traits::Force_field_function_traits::add_options(*workflow.m_workflow.get_options());
  workflow.m_workflow.parse_command_line_with_no_init(argc, argv);

  //First load covalent structures, since they are used in other
  //loaders for computing initial energy (in the selector in
  //particular)

  //To do so, get the index of the covalent structure loader (the last
  //one), load it, then load all other ones.
  workflow.m_workflow.load(workflow.m_workflow.get_number_of_loaders() - 1);
  workflow.m_workflow.load(workflow.m_workflow.get_number_of_loaders() - 2);
  FF_traits::Covalent_structure* S_optim = new FF_traits::Covalent_structure();
  FF_traits::Build_structure_parameters builder;
  builder(cs_loader->get_covalent_structure(0), *S_optim);
  Energy_evaluator::s_SE = S_optim;
  Gradient_evaluator::s_SG = S_optim;
  Sample_random_generator::s_S = S_optim;
  SBL::T_Conformation_to_PDB<EL_sample_type>::s_S = S_optim;
  
  for(std::size_t i = 0; i+2 < workflow.m_workflow.get_number_of_loaders(); i++)
    workflow.m_workflow.load(i);
  
  workflow.initialize();
  workflow.m_workflow.start();

  delete S_optim;
  
  return 0;
}
