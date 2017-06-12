//! \sbl_add_program_to_Applications{sbl-landexp-BH-BLN.exe, Landscape exploration of BLN69 using basins hopping algorithm\, with the lRMSD, Landscape_explorer}

//! Allows atomic moveset in the class T_Sample_extender_module and
//! VMD output in the class T_Record_new_sample_module
#define IS_SAMPLE_MOLECULE

//BLN69 Model
#include "BLN69_traits.hpp"
#include "BLN69_potential_energy_gradient.hpp"

//Geometry
#include <CGAL/Cartesian_d.h>
#include <CGAL/Cartesian.h>

//Explorer
#include <SBL/CSB/Real_value_function_minimizer.hpp>
#include "Exploration_algorithm_basins_hopping.hpp"
#include "Exploration_parameters.hpp"
#include "Distance_functions.hpp"

//Workflow
#include "Landscape_explorer_workflow.hpp"
#include "Landscape_explorer_traits.hpp"


BLN69_traits::Covalent_structure* BLN69_traits::Energy_evaluator::s_S = new BLN69_traits::Covalent_structure();

typedef BLN69_traits::K                                           K;
typedef K::FT                                                     FT;
typedef BLN69_traits::Conformation                                Sample_type;


typedef SBL::CSB::T_Molecular_potential_energy_gradient<BLN69_traits::Covalent_structure, BLN69_traits::Potential_energy_parameters> Gradient_evaluator;

typedef SBL::Models::T_Conformation_with_implicit_height
<BLN69_traits::Conformation, BLN69_traits::Energy_evaluator> EL_sample_type;
typedef SBL::Models::T_Conformation_traits
<EL_sample_type>                                             EL_sample_traits;

//typedef T_Lrmsd_distance<EL_sample_type, FT>                      Distance;
typedef T_Euclidean_distance<EL_sample_type, FT>                  Distance;

//Quench a conformation of BLN69
typedef SBL::CSB::T_Real_value_function_minimizer
<EL_sample_type,
 BLN69_traits::Energy_evaluator,
 Gradient_evaluator>                                   Quencher;

//Generation of a random conformation of BLN69
typedef BLN69_traits::T_BLN69_random_generator<EL_sample_type> Sample_random_generator;
// {
// public:
//   inline EL_sample_type operator()(void)const
//   {
//     BLN_toolbox bln_toolbox;
//     // cartesian coords
//     double q[BLN_DIMENSION];
//     // internal coords
//     double myga_ic[BLN_DIMENSION];
      
//     bln_toolbox.get_randombln(myga_ic, q);
//     std::vector<FT> coords;
//     for(unsigned i = 0; i < BLN_DIMENSION; i++ ) { 
//       coords.push_back(q[i]);
//     }
//     return EL_sample_type(coords.size(), coords.begin(), coords.end());
//   }
// };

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
  BLN69_traits::Covalent_structure_builder()(*BLN69_traits::Energy_evaluator::s_S);
  Workflow workflow("sbl-landexp-BH-BLN", "This explorer is designed for BLN69 using basins hopping algorithm, with the lRMSD.");
  workflow.m_workflow.add_loader<BLN69_traits::Potential_energy_parameters>("Force Field Parameters");
  workflow.start(argc, argv);
  return 0;
}
