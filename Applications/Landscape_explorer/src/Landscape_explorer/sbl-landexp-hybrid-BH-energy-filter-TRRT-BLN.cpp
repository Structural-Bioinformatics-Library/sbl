//! \sbl_add_program_to_Applications{sbl-landexp-hybrid-BH-TRRT-BLN-filter.exe, Landscape exploration of BLN69 using hybrid algorithm with basins hopping and TTRT with quench\, with the lRMSD\, and additional filters on energy, Landscape_explorer}

//! Allows atomic moveset in the class T_Sample_extender_module
#define IS_SAMPLE_MOLECULE

//BLN69 Model
#include "BLN69_traits.hpp"
#include <BLN/BLN_gradient_evaluator.hpp>
#include <BLN/BLN_toolbox.hpp>
#include <SBL/CSB/Molecular_potential_energy.hpp>

//Geometry
#include <CGAL/Cartesian_d.h>
#include <CGAL/Cartesian.h>

#include <SBL/CADS/ANN_metric_space_proximity_tree.hpp>
#include <SBL/CADS/ANN_meta.hpp>

//Explorer
#include <SBL/Models/Conformation_with_implicit_height_traits.hpp>
#include <SBL/CSB/Real_value_function_minimizer.hpp>
#include "Exploration_algorithm_basins_hopping_with_energy_filter.hpp"
#include "Exploration_algorithm_basins_hopping_hybridized.hpp"
#include "Exploration_algorithm_TRRT.hpp"
#include "Exploration_parameters.hpp"
#include "Distance_functions.hpp"

//Workflow
#include "Landscape_explorer_workflow.hpp"
#include "Landscape_explorer_traits.hpp"

typedef BLN69_traits::K                                           K;
typedef K::FT                                                     FT;
typedef BLN69_traits::Conformation                                Sample_type;

class Energy_evaluator : public SBL::CSB::T_Molecular_potential_energy<BLN69_traits::Covalent_structure, BLN69_traits::Potential_energy_parameters> 
{
public:
  typedef SBL::CSB::T_Molecular_potential_energy<BLN69_traits::Covalent_structure, BLN69_traits::Potential_energy_parameters> Base;
  
  //For the minimizer, the input is a const array of double. We make a
  //sample and compute the energy from the sample.
  inline FT operator()(double* const C)const
  {
    std::vector<FT> coords;
    for(unsigned i = 0; i < 207; i++)
      coords.push_back(C[i]);
    Sample_type s(coords.size(), coords.begin(), coords.end());
    return Base::operator()(s.get_covalent_structure());
  }
  
  template <class ConformationWithCovalentStructure>
  inline FT operator()(const ConformationWithCovalentStructure& C)const
  {
    return Base::operator()(C.get_covalent_structure());
  }
};
typedef SBL::Models::T_Conformation_with_implicit_height_traits
<Energy_evaluator, BLN69_traits::Conformation_traits>             EL_sample_traits;
typedef EL_sample_traits::Conformation                            EL_sample_type;

//typedef T_Lrmsd_distance<EL_sample_type, FT>                      Distance;
typedef T_Euclidean_distance<EL_sample_type, FT>                  Distance;

//Quench a conformation of BLN69
typedef SBL::CSB::T_Real_value_function_minimizer
<EL_sample_type, 
 Energy_evaluator,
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

//Selector hybridizing basins hopping selections with TRRT selections
typedef SBL::CADS::T_ANN_metric_space_proximity_tree<Distance>            ANN_proximity_tree;
typedef SBL::CADS::T_ANN_meta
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
  workflow.start(argc, argv);
  return 0;
}
