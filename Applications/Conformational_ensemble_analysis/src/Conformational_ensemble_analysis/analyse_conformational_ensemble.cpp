#include "Conformational_clustering_density_functions.hpp"
#include <SBL/CADS/ANN_metric_space_proximity_tree.hpp>
#include <SBL/CADS/ANN_meta.hpp>
#include <SBL/Models/Elevated_sample.hpp>
#include <SBL/Models/Points_d_file_loader.hpp>
#include <SBL/GT/Morse_theory_based_watershed_transform.hpp>

#include <SBL/Modules/Module_manager_base.hpp>
#include <SBL/Modules/Nearest_neighbors_graph_builder_module.hpp>
#include <SBL/Modules/Morse_theory_based_watershed_transform_module.hpp>
#include "Conformational_ensemble_analysis_module.hpp"
//#include "NNG_builder_module.hpp"

struct Traits
{

  typedef SBL::Models::T_Elevated_sample<> Conformation;

  typedef boost::property<boost::edge_weight_t, Conformation::Kernel::FT>                                    Edge_property;

  typedef boost::adjacency_list<boost::vecS, boost::vecS, boost::undirectedS, Conformation, Edge_property>   Graph;

  typedef Graph                                                                                              Nearest_neighbors_graph;

  struct Nearest_neighbors_distance
  {
    typedef Conformation::Kernel::FT       FT;
    typedef Conformation Point;
    inline FT operator()(const Conformation& p, const Conformation& q)const
    {
      return CGAL::sqrt((p - q).squared_length());
    }

  };

  template <class DistanceType>
  struct Nearest_neighbors_query : public SBL::CADS::T_ANN_meta<SBL::CADS::T_ANN_metric_space_proximity_tree<DistanceType> >
  {
    inline Nearest_neighbors_query(DistanceType& dist) : SBL::CADS::T_ANN_meta<SBL::CADS::T_ANN_metric_space_proximity_tree<DistanceType> >(dist){}
  };

  struct Elevated_graph_traits
  {
    typedef Nearest_neighbors_graph Graph;
    
    //  typedef T_Conformational_clustering_density_function_from_neighbors<K>      Elevated_graph_function;

    typedef T_Conformational_clustering_density_function_from_distance_to_neighbors<Conformation::Kernel>  Elevated_graph_function;

    //  typedef T_Conformational_clustering_density_function_from_gaussian<K>               Elevated_graph_function;
  };

};//end Traits

// Loadind the data used by the module
//i===============================================================================

typedef SBL::Models::T_Points_d_file_loader<Traits::Conformation> Conformations_file_loader;

// The module input and the module itself
//i===============================================================================
class NNG_builder_input : public SBL::Modules::Module_input
{
  Conformations_file_loader* file_loader_ptr;
public:

  //Second define the constructor that will initialize these data
  //structures,
  NNG_builder_input(Conformations_file_loader& file_loader)
    : file_loader_ptr(&file_loader)
  {}
  NNG_builder_input()
    : file_loader_ptr(NULL)
  {assert(false);}

  std::vector<Traits::Conformation>::iterator points_begin() {assert(file_loader_ptr != NULL); return file_loader_ptr->get_data().begin();}
  std::vector<Traits::Conformation>::iterator points_end() {assert(file_loader_ptr != NULL); return file_loader_ptr->get_data().end();}
    
};

// The module input and the module itself
//i===============================================================================
class CEA_input : public SBL::Modules::Module_input
{
public:

  typedef std::vector<Traits::Conformation>::iterator                                Points_iterator;
  SBL::Modules::T_Nearest_neighbors_graph_builder_module<NNG_builder_input, Traits>* nng_builder_module_ptr;
  Conformations_file_loader* file_loader_ptr;

  public:

    //Second define the constructor that will initialize these data
    //structures,
  CEA_input(Conformations_file_loader& file_loader, 
	    SBL::Modules::T_Nearest_neighbors_graph_builder_module<NNG_builder_input, Traits>& nng_builder_module)
    : file_loader_ptr(&file_loader), nng_builder_module_ptr(&nng_builder_module)
  {}

  Points_iterator points_begin(){return this->file_loader_ptr->get_data().begin();}
  Points_iterator points_end(){return this->file_loader_ptr->get_data().end();}
  Traits::Graph& get_graph(){return this->nng_builder_module_ptr->get_nearest_neighbors_graph();}
};

// The module input and the module itself
//i===============================================================================
class Watershed_transform_input : public SBL::Modules::Module_input
{
  SBL::Modules::T_Nearest_neighbors_graph_builder_module<NNG_builder_input, Traits>* nng_builder_module_ptr;
public:

  //Second define the constructor that will initialize these data
  //structures,
  Watershed_transform_input(SBL::Modules::T_Nearest_neighbors_graph_builder_module<NNG_builder_input, Traits>& nng_builder_module)
    : nng_builder_module_ptr(&nng_builder_module)
  {}

  Traits::Graph& get_graph(){return this->nng_builder_module_ptr->get_nearest_neighbors_graph();}    
};

// The manager
//i===============================================================================
// First, define the manager of this application, which uses a file
// loader for conformations in a file
class My_manager : public SBL::Modules::Module_manager_base
{

public:

  typedef SBL::Modules::Module_manager_base Base;

  // The file loader used for loading integers
  Conformations_file_loader conformational_ensemble_loader;

  SBL::Modules::T_Nearest_neighbors_graph_builder_module<NNG_builder_input, Traits> build_nng;
  T_Conformational_ensemble_analysis_module<CEA_input, Traits>                      cea;
  SBL::Modules::T_Morse_theory_based_watershed_transform_module<Watershed_transform_input, Traits, true> watershed_transform;

  // Initialize the manager by initializing the input of the MST for NNG _module class
  My_manager() : Base("analyse_conformational_ensemble")
  {
    //add the file loader to the manager
    Base::register_loader(conformational_ensemble_loader);

    Base::register_module(build_nng, NNG_builder_input(conformational_ensemble_loader), "Building the Nearest Neighbor Graph of the Conformation Ensemble...", true);
    Base::register_module(cea, CEA_input(conformational_ensemble_loader, build_nng), "Analyzing the input Nearest Neighbor Graph...", false);
    Base::register_module(watershed_transform, Watershed_transform_input(build_nng), "Clustering Analysis of the NNG...", false);

  }
};//end My_manager


// Main
//i===============================================================================
int main(int argc, char *argv[])
{

  My_manager manager;
  manager.parse_command_line(argc, argv);
  manager.run_application();
  return 0;
}
