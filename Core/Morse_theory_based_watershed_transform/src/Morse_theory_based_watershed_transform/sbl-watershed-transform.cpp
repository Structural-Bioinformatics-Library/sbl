//! \addExecutableToApplications{sbl-watershed-transform.exe, Computes the watershed transform of an ensemble of d-dimensional points with a given weight, Morse_theory_based_watershed_transform}

#include <CGAL/Cartesian_d.h>
#include <SBL/CSB/Least_RMSD_cartesian.hpp>

#include <SBL/Modules/Nearest_neighbors_graph_builder_module.hpp>
#include <SBL/Modules/Morse_theory_based_watershed_transform_module.hpp>

#include "Morse_theory_based_watershed_transform_traits.hpp"
#include <SBL/Modules/Module_manager_base.hpp>

typedef CGAL::Cartesian_d<double>                                     K;
typedef SBL::CSB::T_Least_RMSD_cartesian<K::Point_d>                  Distance;
typedef T_Morse_theory_based_watershed_transform_traits<K, Distance>  Traits;

typedef SBL::Models::T_Points_d_file_loader<Traits::Point_d>          Points_loader;

struct NNG_input : public SBL::Modules::Module_input
{
  Points_loader* file_loader_ptr;
  NNG_input(Points_loader& file_loader):file_loader_ptr(&file_loader){}
  NNG_input():file_loader_ptr(NULL) {assert(false);}
  //here conversion from points_d to elevated_points requested !
  std::vector<Traits::Point_d>::iterator points_begin(){return file_loader_ptr->get_data().begin();}
  std::vector<Traits::Point_d>::iterator points_end()  {return file_loader_ptr->get_data().end();}
};
typedef SBL::Modules::T_Nearest_neighbors_graph_builder_module<NNG_input, Traits>  NNG_module;

struct Watershed_transform_input : public SBL::Modules::Module_input
{
  NNG_module* nng_builder_module_ptr;
  Watershed_transform_input(NNG_module& nng_builder_module):nng_builder_module_ptr(&nng_builder_module){}
  const Traits::Nearest_neighbors_graph& get_graph(){return this->nng_builder_module_ptr->get_nearest_neighbors_graph();}    
};
typedef SBL::Modules::T_Morse_theory_based_watershed_transform_module<Watershed_transform_input,
								      Traits>                     Watershed_transform_module;



class Morse_theory_based_watershed_transform_manager : public SBL::Modules::Module_manager_base
{

public:

  typedef SBL::Modules::Module_manager_base Base;

  // The file loader used for loading integers
  Points_loader               points_loader;
  NNG_module                  build_nng;
  Watershed_transform_module  clustering_engine;

  Morse_theory_based_watershed_transform_manager() : Base("sbl-watershed-transform")
  {
    //add the file loader to the manager
    Base::register_loader(points_loader);

    Base::register_module(build_nng, NNG_input(points_loader), 
			  "Building the Nearest Neighbor Graph of the Points Ensemble...", true);
    Base::register_module(clustering_engine, Watershed_transform_input(build_nng), 
			  "Clustering Analysis of the NNG using Watershed Transform...", true);

  }
};//end My_manager

int main(int argc, char *argv[])
{
  Morse_theory_based_watershed_transform_manager manager;
  manager.parse_command_line(argc, argv);
  manager.run_application();
  return 0;
}

