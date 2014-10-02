#ifndef _CONFORMATIONAL_ENSEMBLE_COMPARISON_TRAITS_HPP_
#define _CONFORMATIONAL_ENSEMBLE_COMPARISON_TRAITS_HPP_

#include <SBL/Models/Sample_as_point_d.hpp>
#include <SBL/Models/Conformations_file_loader.hpp>

#include <SBL/CSB/Least_RMSD_cartesian.hpp>

#include "Point_cloud_hausdorff_distance_d_module.hpp"

//List of classes
class Conformational_ensemble_comparison_traits;
class Hausdorff_distance_input;

struct Conformational_ensemble_comparison_traits
{

  //Required by all the modules
  typedef SBL::Models::T_Sample_as_point_d<>              Conformation;

  typedef SBL::CSB::T_Least_RMSD_cartesian<Conformation>  Distance;

};//end Conformational_ensemble_comparison_traits


typedef SBL::Models::T_Conformations_file_loader
<Conformational_ensemble_comparison_traits::Conformation>                    Conformations_loader;

// Hausdorff Distance Module
//i===============================================================================
class Hausdorff_distance_input : public SBL::Modules::Module_input
{
  Conformations_loader* file_loader_ptr;
public:
  inline Hausdorff_distance_input(Conformations_loader& file_loader)
    : file_loader_ptr(&file_loader)
  {}
  inline Hausdorff_distance_input(void)
    : file_loader_ptr(NULL)
  {assert(false);}

  inline std::vector<Conformational_ensemble_comparison_traits::Conformation>::iterator source_begin() {assert(file_loader_ptr != NULL); return file_loader_ptr->get_data(0).begin();}
  inline std::vector<Conformational_ensemble_comparison_traits::Conformation>::iterator source_end() {assert(file_loader_ptr != NULL); return file_loader_ptr->get_data(0).end();}

  inline std::vector<Conformational_ensemble_comparison_traits::Conformation>::iterator target_begin() {assert(file_loader_ptr != NULL); return file_loader_ptr->get_data(1).begin();}
  inline std::vector<Conformational_ensemble_comparison_traits::Conformation>::iterator target_end() {assert(file_loader_ptr != NULL); return file_loader_ptr->get_data(1).end();}
}; 

typedef SBL::Modules::T_Point_cloud_hausdorff_distance_d_module
<Hausdorff_distance_input, Conformational_ensemble_comparison_traits>        Hausdorff_distance_module;


#endif
