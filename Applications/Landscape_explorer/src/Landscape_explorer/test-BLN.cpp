//Geometry
#include <CGAL/Cartesian_d.h>
#include <CGAL/Cartesian.h>
#include <SBL/Models/Elevated_sample_with_implicit_height.hpp>
#include <SBL/Models/Sample_manipulators.hpp>
#include "Landscape_explorer_basins_hopping.hpp"
#include "Landscape_explorer_TRRT.hpp"
#include "Landscape_explorer_stratified.hpp"
#include "Landscape_explorer_TRRT_with_quench.hpp"
#include "Landscape_explorer_BH_with_hybrid_selector.hpp"
#include "Landscape_explorer_parameters.hpp"
#include "Landscape_explorer_distances.hpp"
#include "Sample_quencher.hpp"

#ifndef IS_SAMPLE_MOLECULE
#define IS_SAMPLE_MOLECULE
#endif

#include <SBL/CADS/ANN_metric_space_proximity_tree.hpp>
#include <SBL/CADS/ANN_meta.hpp>

#include <BLN/BLN_energy_evaluator.hpp>
#include <BLN/BLN_gradient_evaluator.hpp>
#include <BLN/BLN_toolbox.hpp>
#include <SBL/Models/BLN_conformation.hpp>

#include "Landscape_explorer_workflow.hpp"
#include "Landscape_explorer_traits.hpp"

typedef double                                                    FT;

typedef CGAL::Cartesian_d<FT>                                     K;

typedef T_BLN_conformation<K>                                     Sample_type;

typedef SBL::Models::T_Elevated_sample_with_implicit_height
<T_BLN_energy_evaluator<FT>, Sample_type>                         EL_sample_type;
  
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

//typedef T_Euclidean_distance<EL_sample_type, FT>            Distance;
typedef T_Lrmsd_distance<EL_sample_type, FT>                Distance;

//typedef T_Landscape_explorer_parameters_default<FT, Distance>               Landscape_explorer_parameters_base;
typedef T_Landscape_explorer_parameters_with_layers<FT, Distance>               Landscape_explorer_parameters_base;

typedef SBL::CADS::T_ANN_metric_space_proximity_tree<Distance>     ANN_proximity_tree;
typedef SBL::CADS::T_ANN_meta<ANN_proximity_tree, Landscape_explorer_parameters_base::Is_lower_sample> Search_engine;

//typedef T_Sample_selector_for_TRRT<EL_sample_type, Sample_random_generator, Search_engine> Sample_selector;
typedef T_Sample_selector_for_BH<EL_sample_type, Sample_random_generator> Sample_selector_main;
typedef T_Sample_selector_for_TRRT<EL_sample_type, Sample_random_generator, Search_engine> Sample_selector_hybridizer;
typedef T_Sample_selector_hybrid_for_BH<Sample_selector_main, Sample_selector_hybridizer> Sample_selector;

typedef T_Sample_quencher<EL_sample_type,
			  T_BLN_energy_evaluator<FT>,
			  T_BLN_gradient_evaluator<FT> >          Quencher;

typedef T_Landscape_explorer_TRRT_with_quench<EL_sample_type,
					      Sample_selector,
					      Landscape_explorer_parameters_base::Is_lower_sample,
					      Quencher>             Sampled_landscape_data_structure_base;
//typedef T_Landscape_explorer_TRRT<EL_sample_type,
// 				  Sample_selector>                Sampled_landscape_data_structure;
//typedef T_Landscape_explorer_basins_hopping<EL_sample_type,
//  					    Quencher,
// 					    Sample_selector>        Sampled_landscape_data_structure;
typedef T_Landscape_explorer_stratified<Sampled_landscape_data_structure_base, Quencher> Sampled_landscape_data_structure;

//typedef T_Landscape_explorer_parameters_with_reinit<Landscape_explorer_parameters_base>           Landscape_explorer_parameters;
//typedef T_Landscape_explorer_parameters_with_memory<Landscape_explorer_parameters_base,
//                                                  Sampled_landscape_data_structure::EL_sample_rep>  Landscape_explorer_parameters;
typedef T_Landscape_explorer_parameters_with_sample_map
<Landscape_explorer_parameters_base, EL_sample_type, Sampled_landscape_data_structure::EL_sample_rep> Landscape_explorer_parameters;   

typedef T_Landscape_explorer_traits<Sampled_landscape_data_structure,
				    Landscape_explorer_parameters,
				    Distance,
				    Quencher>                         Traits;
typedef T_Landscape_explorer_workflow<Traits>                         Workflow;

int main(int argc, char *argv[])
{
  Workflow workflow("landscape-explorer", "Explorer bla bla bla");
  workflow.start(argc, argv);
  return 0;
}
