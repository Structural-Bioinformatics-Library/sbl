#include "Conformational_clustering_density_functions.hpp"
#include <SBL/CADS/ANN_metric_space_proximity_tree.hpp>
#include <SBL/CADS/ANN_meta.hpp>
#include <SBL/Models/BLN_conformation.hpp>
#include "Energy_landscape_sample.hpp"
#include <SBL/Models/Points_d_file_loader.hpp>
#include <SBL/GT/Morse_theory_based_watershed_transform.hpp>

#include <SBL/Modules/Module_manager_base.hpp>
#include <SBL/Modules/Nearest_neighbors_graph_builder_module.hpp>
#include <SBL/Modules/Morse_theory_based_watershed_transform_module.hpp>
#include "NNG_quencher_module.hpp"
#include <CGAL/Cartesian_d.h>
#include <SBL/CSB/Least_RMSD_cartesian.hpp>

struct Traits
{ 
  typedef double                                       NT;

  typedef CGAL::Cartesian_d<NT>                        Kernel_d;

  typedef T_BLN_conformation<Kernel_d>                 Sample;

  typedef T_EL_sample<Sample>                          EL_sample;

  typedef Sample*                                      Sample_rep;

  typedef EL_sample*                                   EL_sample_rep;

  typedef boost::property<boost::edge_weight_t, Sample::Kernel::FT>                                                       Edge_property;

  typedef boost::adjacency_list<boost::vecS, boost::vecS, boost::undirectedS, EL_sample_rep, Edge_property>                                                                                  Nearest_neighbors_graph;

  struct Nearest_neighbors_distance
  {
    typedef NT                          FT;
    typedef EL_sample_rep               Point;
    typedef SBL::CSB::T_Least_RMSD_cartesian<EL_sample, FT>          lRMSD;
    inline FT operator()(const Point& p, const Point& q)const
    {    
      return lRMSD()(SBL::Models::get_sample(p), SBL::Models::get_sample(q));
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

    typedef T_Conformational_clustering_density_function_from_distance_to_neighbors<Kernel_d>  Elevated_graph_function;

    //  typedef T_Conformational_clustering_density_function_from_gaussian<K>               Elevated_graph_function;
  };

  typedef SBL::GT::T_Morse_theory_based_watershed_transform_for_minima<Elevated_graph_traits>   Watershed_transform;

};//end Traits

// Loadind the data used by the module
//i===============================================================================

typedef SBL::Models::T_Points_d_file_loader<Traits::Sample> File_loader;

// The module input and the module itself
//i===============================================================================
class NNG_builder_module : public SBL::Modules::T_Nearest_neighbors_graph_builder_module<Traits>
{
public:

  // Input for this module
  class Module_input : public SBL::Modules::T_Nearest_neighbors_graph_builder_module<Traits>::Module_input
  {
    typedef typename SBL::Modules::T_Nearest_neighbors_graph_builder_module<Traits>::Module_input Base;
    File_loader* file_loader_ptr;
  public:

    //Second define the constructor that will initialize these data
    //structures,
    Module_input(File_loader& file_loader)
      : Base(), file_loader_ptr(&file_loader)
    {}
    
    void build(void){
      if(this->file_loader_ptr->get_number_of_data() > 0)
	for(unsigned i = 0; i < this->file_loader_ptr->get_data().size(); i++)
	  {
	    Traits::EL_sample_rep p;
	    SBL::Models::make_sample(this->file_loader_ptr->get_data()[i].dimension(),
				     this->file_loader_ptr->get_data()[i].cartesian_begin(),
				     this->file_loader_ptr->get_data()[i].cartesian_end(),
				     p);
	    Base::points.push_back(p);
	  }
    }
  };
};


struct Watershed_module : public SBL::Modules::T_Morse_theory_based_watershed_transform_module<Traits>
{
  struct Module_input : public SBL::Modules::T_Morse_theory_based_watershed_transform_module<Traits>::Module_input
  {
    NNG_builder_module* nng_ptr;
    inline Module_input(NNG_builder_module& nng)
      : nng_ptr(&nng)
    {}
    void build(void)
    {
      SBL::Modules::T_Morse_theory_based_watershed_transform_module<Traits>::Module_input::graph = &nng_ptr->get_nearest_neighbors_graph();
    }
  };
}; 

struct NNG_quencher_input : public SBL::Modules::Module_base::Module_input
{
  NNG_builder_module* nng_ptr;
  inline NNG_quencher_input(NNG_builder_module& nng)
    : nng_ptr(&nng)
  {}
  
  Traits::Nearest_neighbors_graph& get_nearest_neighbors_graph()
  { return nng_ptr->get_nearest_neighbors_graph();}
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
  File_loader file_loader;

  NNG_builder_module build_nng;
  T_NNG_quencher_module<NNG_quencher_input, Traits>  quencher;
  Watershed_module   watershed;

  // Initialize the manager by initializing the input of the MST for NNG _module class
  My_manager() : Base("experimental-tg-builder")
  {
    //add the file loader to the manager
    Base::register_loader(file_loader);

    Base::register_module(build_nng, file_loader, "Building the Nearest Neighbor Graph of the Conformation Ensemble...", false);
    Base::register_module(quencher, NNG_quencher_input(build_nng), "Quenching vertices of NNG and inserting them...", true);
    Base::register_module(watershed, build_nng, "Making the transition graph from watershed transform...", true);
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
