#include "Conformational_clustering_density_functions.hpp"
#include <SBL/CADS/ANN_metric_space_proximity_tree.hpp>
#include <SBL/CADS/ANN_meta.hpp>
#include <SBL/Models/Elevated_sample.hpp>
#include <SBL/Models/Points_d_file_loader.hpp>
#include <SBL/GT/Morse_theory_based_watershed_transform.hpp>

#include <SBL/Modules/Module_manager_base.hpp>
#include <SBL/Modules/Nearest_neighbors_graph_builder_module.hpp>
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

  typedef SBL::GT::T_Morse_theory_based_watershed_transform_for_maxima<Elevated_graph_traits>   Watershed_transform;

};//end Traits

// Loadind the data used by the module
//i===============================================================================

typedef SBL::Models::T_Points_d_file_loader<Traits::Conformation> Conformations_file_loader;

// The module input and the module itself
//i===============================================================================
class NNG_builder_module : public SBL::Modules::T_Nearest_neighbors_graph_builder_module<Traits>
{
public:

  // Input for this module
  class Module_input : public SBL::Modules::T_Nearest_neighbors_graph_builder_module<Traits>::Module_input
  {
    typedef typename SBL::Modules::T_Nearest_neighbors_graph_builder_module<Traits>::Module_input Base;
    Conformations_file_loader* file_loader_ptr;
  public:

    //Second define the constructor that will initialize these data
    //structures,
    Module_input(Conformations_file_loader& file_loader)
      : Base(), file_loader_ptr(&file_loader)
    {}
    
    void build(void){
      if(this->file_loader_ptr->get_number_of_data() > 0)
	std::copy(this->file_loader_ptr->get_data().begin(), this->file_loader_ptr->get_data().end(),
		  std::back_inserter(Base::points));
    }
  };
};
class Sampling_diversity_assessment_module : public Sampling_diversity_assessment_module<Traits>
{
public:

  // Input for this module
  class Module_input : public Sampling_diversity_assessment_module<Traits>::Module_input
  {
    typedef typename SBL::Modules::Sampling_diversity_assessment_module<Traits>::Module_input Base;
    Conformations_file_loader* file_loader_ptr;
  public:

    //Second define the constructor that will initialize these data
    //structures,
    Module_input(Conformations_file_loader& file_loader)
      : Base(), file_loader_ptr(&file_loader)
    {}
    
    void build(void){
      if(this->file_loader_ptr->get_number_of_data() > 0)
	std::copy(this->file_loader_ptr->get_data().begin(), this->file_loader_ptr->get_data().end(),
		  std::back_inserter(Base::points));
    }
  };
};


// The module input and the module itself
//i===============================================================================
class CEA_module : public T_Conformational_ensemble_analysis_module<Traits>
{
public:

  // Input for this module
  class Module_input : public T_Conformational_ensemble_analysis_module<Traits>::Module_input
  {
    typedef T_Conformational_ensemble_analysis_module<Traits>::Module_input Base;
    NNG_builder_module* nng_builder_module_ptr;
  public:

    //Second define the constructor that will initialize these data
    //structures,
    Module_input(NNG_builder_module& nng_builder_module)
      : Base(), nng_builder_module_ptr(&nng_builder_module)
    {

    }

    void build(void){
      Base::G = &this->nng_builder_module_ptr->get_nearest_neighbors_graph();
    }
  };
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

  NNG_builder_module build_nng;
  CEA_module         cea;

  // Initialize the manager by initializing the input of the MST for NNG _module class
  My_manager() : Base("analyse_conformational_ensemble")
  {
    //add the file loader to the manager
    Base::register_loader(conformational_ensemble_loader);

    Base::register_module(build_nng, conformational_ensemble_loader, "Building the Nearest Neighbor Graph of the Conformation Ensemble...", true);
    Base::register_module(cea, build_nng, "Analyzing the input Nearest Neighbor Graph...", false);
    //    Base::register_module(watershed-transform, MST_for_NNG_module::Module_input(build_nng), "Computing the minimum spanning tree of the nng...", false);


    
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
