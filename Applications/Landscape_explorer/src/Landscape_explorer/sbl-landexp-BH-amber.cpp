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

//1) make the random generator, a stupid one first

//2) find how to init covalent structures

//3) change conformations so that it is enough flexible to be used
//with any kind of structure

//4) make a better random generator

typedef Amber_traits::K                                           K;
typedef K::FT                                                     FT;
typedef Amber_traits::Conformation                                Sample_type;


typedef Amber_traits::Energy_evaluator                            Energy_evaluator;
typedef Amber_traits::Gradient_evaluator                          Gradient_evaluator;

Amber_traits::Covalent_structure* Energy_evaluator::s_S = new Amber_traits::Covalent_structure();
Amber_traits::Covalent_structure* Gradient_evaluator::s_S = new Amber_traits::Covalent_structure();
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
  //Amber_traits::Covalent_structure_builder()(*Energy_evaluator::s_S);
  //Amber_traits::Covalent_structure_builder()(*Gradient_evaluator::s_S);
  //Amber_traits::Covalent_structure_builder()(*Gradient_evaluator::s_S);
  Workflow workflow("sbl-landexp-BH-amber", "This explorer is designed for Amber force field using basins hopping algorithm, with the lRMSD.");
  workflow.m_workflow.add_loader<Amber_traits::Potential_energy_parameters>("Force Field Parameters");
  workflow.start(argc, argv);
  return 0;
}
