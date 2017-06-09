//! \sbl_add_program_to_Applications{sbl-landexp-BH-BLN.exe, Landscape exploration of BLN69 using basins hopping algorithm\, with the lRMSD, Landscape_explorer}

//! Allows atomic moveset in the class T_Sample_extender_module and
//! VMD output in the class T_Record_new_sample_module
#define IS_SAMPLE_MOLECULE

//Amber force field types
#include "Amber_traits.hpp"
#include <SBL/Models/Conformation_with_implicit_height_traits.hpp>

//Explorer
#include <SBL/CSB/Real_value_function_minimizer.hpp>
#include "Exploration_algorithm_basins_hopping.hpp"
#include "Exploration_parameters.hpp"
#include "Distance_functions.hpp"

//Workflow
#include "Landscape_explorer_workflow.hpp"
#include "Landscape_explorer_traits.hpp"


//TODO :

//2) we need to set covalent structures before intializing samples,
//since the selector requires to compute energy and gradient to be
//initialized

//3) make a better random generator

//4) change conformations so that it is enough flexible to be used
//with any kind of structure

typedef Amber_traits::K                                           K;
typedef K::FT                                                     FT;
typedef Amber_traits::Conformation                                Sample_type;


typedef Amber_traits::Energy_evaluator                            Energy_evaluator;
typedef Amber_traits::Gradient_evaluator                          Gradient_evaluator;

Amber_traits::Covalent_structure* Energy_evaluator::s_S = NULL;
Amber_traits::Covalent_structure* Gradient_evaluator::s_S = NULL;
//This covalent structure has to be initialized properly.

typedef SBL::Models::T_Conformation_with_implicit_height_traits
<Energy_evaluator, Amber_traits::Conformation_traits>             EL_sample_traits;
typedef EL_sample_traits::Conformation                            EL_sample_type;

typedef T_Lrmsd_distance<EL_sample_type, FT>                      Distance;
//typedef T_Euclidean_distance<EL_sample_type, FT>                  Distance;

//Quench a conformation of Amber
typedef SBL::CSB::T_Real_value_function_minimizer
<EL_sample_type,
 Energy_evaluator,
 Gradient_evaluator>                                             Quencher;

//Generation of a random conformation
typedef Amber_traits::T_Conformation_random_generator<EL_sample_type>   Sample_random_generator;

//Base parameters used for exploring
typedef T_Exploration_parameters_default<FT, Distance>           Exploration_parameters_base;

//Base selector for algorithm basins hopping
typedef T_Sample_selector_for_BH
<EL_sample_type, Sample_random_generator>                        Sample_selector;

typedef T_Sample_extender_for_BH<EL_sample_type, Quencher>       Sample_extender;

//Base data structure for algorithm basins hopping
typedef T_Exploration_algorithm_basins_hopping<EL_sample_type,
					       Sample_selector,
					       Sample_extender>  Exploration_algorithm;

typedef T_Exploration_parameters_with_reinit
<Exploration_parameters_base>                                    Exploration_parameters;  

typedef T_Landscape_explorer_traits<Exploration_algorithm,
				    Exploration_parameters,
				    Distance,
				    Quencher>                   Traits;
typedef T_Landscape_explorer_workflow<Traits>                   Workflow;

int main(int argc, char *argv[])
{
  Workflow workflow("sbl-landexp-BH-amber", "This explorer is designed for Amber force field using basins hopping algorithm, with the lRMSD.");
  workflow.m_workflow.add_loader<Amber_traits::Potential_energy_parameters>("Force Field Parameters");
  Amber_traits::Covalent_structure_loader* loader = workflow.m_workflow.add_loader<Amber_traits::Covalent_structure_loader>("Covalent Structure");
  workflow.m_workflow.parse_command_line(argc, argv);

  //First load covalent structures, since they are used in other
  //loaders for computing initial energy (in the selector in
  //particular)

  //To do so, get the index of the covalent structure loader (the last
  //one), load it, then load all other ones.
  workflow.m_workflow.load(workflow.m_workflow.get_number_of_loaders() - 1);
  Energy_evaluator::s_S = &loader->get_covalent_structure(0);
  Gradient_evaluator::s_S = &loader->get_covalent_structure(0);
  Sample_random_generator::s_S = &loader->get_covalent_structure(0);

  for(std::size_t i = 0; i+1 < workflow.m_workflow.get_number_of_loaders(); i++)
    workflow.m_workflow.load(i);
  
  workflow.initialize();
  workflow.m_workflow.start(); 
  return 0;
}
