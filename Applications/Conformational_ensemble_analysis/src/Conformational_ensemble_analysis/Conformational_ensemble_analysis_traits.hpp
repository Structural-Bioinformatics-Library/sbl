#ifndef _CONFORMATIONAL_ENSEMBLE_ANALYSIS_TRAITS_HPP_
#define _CONFORMATIONAL_ENSEMBLE_ANALYSIS_TRAITS_HPP_

#include <SBL/Models/Elevated_sample.hpp>
#include <SBL/Models/Conformations_file_loader.hpp>

#include <SBL/CADS/ANN_metric_space_proximity_tree.hpp>
#include <SBL/CADS/ANN_meta.hpp>
#include <SBL/CSB/Least_RMSD_cartesian.hpp>
#include <SBL/CSB/External_distance.hpp>

#include "Conformational_ensemble_density_functions.hpp"
#include <SBL/GT/Morse_theory_based_watershed_transform.hpp>

#include "Conformational_ensemble_sampling_diversity_analysis_module.hpp"
#include <SBL/Modules/Nearest_neighbors_graph_builder_module.hpp>
#include "Conformational_ensemble_MST_module.hpp"
#include <SBL/Modules/Morse_theory_based_watershed_transform_module.hpp>
#include "Conformational_ensemble_reference_samples_module.hpp"

//List of classes
struct Conformational_ensemble_analysis_traits;
class Sampling_diversity_input;
class NNG_input;
class MST_input;
class Watershed_transform_input;
class Maxima_to_reference_input;

template <class Kernel, class DistanceFunction, template <class GraphType> class TDensityfunction>
class T_Conformational_ensemble_analysis_traits
{
public:

  typedef SBL::Models::T_Elevated_sample<Kernel>                              Conformation;

  typedef DistanceFunction                                                    Distance;

  typedef DistanceFunction                                                    Nearest_neighbors_distance;

  typedef boost::property<boost::edge_weight_t, typename DistanceBase::FT>    Edge_property;

  typedef boost::adjacency_list<boost::vecS, boost::vecS, boost::undirectedS, 
				Point_d, Edge_property>                       Nearest_neighbors_graph;

  template <class DistanceType>
  class Nearest_neighbors_query : public SBL::CADS::T_ANN_meta<SBL::CADS::T_ANN_metric_space_proximity_tree<DistanceType> >
  {
  public:
    inline Nearest_neighbors_query(DistanceType& dist) : SBL::CADS::T_ANN_meta<SBL::CADS::T_ANN_metric_space_proximity_tree<DistanceType> >(dist){}
  };//end class Nearest_neighbors_query 

  class Distance_graph_function
  {
  public:
    typedef typename Kernel::FT FT;
    typedef typename boost::graph_traits<Nearest_neighbors_graph>::vertex_descriptor Point;
  private:
    const Nearest_neighbors_graph* m_graph;
  public:
    inline Distance_graph_function(const Nearest_neighbors_graph* graph = NULL)
      : m_graph(graph)
    {
      assert(graph != NULL);
    }
    inline FT operator()(const Point& u, const Point& v)const
    {
      return Nearest_neighbors_distance()((*this->m_graph)[u], (*this->m_graph)[v]);
    } 
  };

  typedef TDensityFunction<Nearest_neighbors_graph>                           Morse_function;

  //Required by sampling diversity: representation of an atom of the conformation
  typedef CGAL::Cartesian<typename Kernel::FT>::Point_3                       Point_3;

  // typedef SBL::CSB::T_Least_RMSD_cartesian<Conformation>                                                     Distance;

  template <class DistanceType>
  struct Nearest_neighbors_query : public SBL::CADS::T_ANN_meta<SBL::CADS::T_ANN_metric_space_proximity_tree<DistanceType> >
  {
    inline Nearest_neighbors_query(DistanceType& dist) : SBL::CADS::T_ANN_meta<SBL::CADS::T_ANN_metric_space_proximity_tree<DistanceType> >(dist){}
  };//end struct Nearest_neighbors_query 

};//end Conformational_ensemble_analysis_traits

  
    
// typedef T_Conformational_ensemble_density_function_from_neighbors<K>              Elevated_graph_function;
// typedef T_Conformational_ensemble_density_function_from_distance_to_neighbors<K>  Elevated_graph_function;
typedef T_Conformational_ensemble_density_function_from_inverse_distance_to_neighbors<K>  Elevated_graph_function;
// typedef T_Conformational_ensemble_density_function_from_gaussian<K>               Elevated_graph_function;



typedef SBL::Models::T_Conformations_file_loader
<Conformational_ensemble_analysis_traits::Conformation>                    Conformations_loader;

// Sampling Diversity Module
//i===============================================================================
class Sampling_diversity_input : public SBL::Modules::Module_input
{
  Conformations_loader* file_loader_ptr;
public:
  inline Sampling_diversity_input(Conformations_loader& file_loader)
    : file_loader_ptr(&file_loader)
  {}
  inline Sampling_diversity_input(void)
    : file_loader_ptr(NULL)
  {assert(false);}

  inline std::vector<Conformational_ensemble_analysis_traits::Conformation>::iterator points_begin() {assert(file_loader_ptr != NULL); return file_loader_ptr->get_data().begin();}
  inline std::vector<Conformational_ensemble_analysis_traits::Conformation>::iterator points_end() {assert(file_loader_ptr != NULL); return file_loader_ptr->get_data().end();}
}; 

typedef SBL::Modules::T_Conformational_ensemble_sampling_diversity_analysis_module
<Sampling_diversity_input, Conformational_ensemble_analysis_traits>        Sampling_diversity_module;

// NNG Module input and the module itself
//i===============================================================================
class NNG_input : public SBL::Modules::Module_input
{
  Conformations_loader* file_loader_ptr;
public:

  //Second define the constructor that will initialize these data
  //structures,
  NNG_input(Conformations_loader& file_loader)
    : file_loader_ptr(&file_loader)
  {}
  NNG_input()
    : file_loader_ptr(NULL)
  {assert(false);}

  std::vector<Conformational_ensemble_analysis_traits::Conformation>::iterator points_begin() {assert(file_loader_ptr != NULL); return file_loader_ptr->get_data().begin();}
  std::vector<Conformational_ensemble_analysis_traits::Conformation>::iterator points_end() {assert(file_loader_ptr != NULL); return file_loader_ptr->get_data().end();}
    
};

typedef SBL::Modules::T_Nearest_neighbors_graph_builder_module
<NNG_input, Conformational_ensemble_analysis_traits>                       NNG_module;

// Module input for the MST computation of the NNG and the module itself
//i===============================================================================
class MST_input : public SBL::Modules::Module_input
{
  NNG_module* nng_builder_module_ptr;  
public:
  inline MST_input(NNG_module& nng_builder_module)
    : nng_builder_module_ptr(&nng_builder_module)
  {}
  
  inline Conformational_ensemble_analysis_traits::Nearest_neighbors_graph& get_nearest_neighbors_graph(void)
  {return this->nng_builder_module_ptr->get_nearest_neighbors_graph();}
};


typedef SBL::Modules::T_Conformational_ensemble_MST_module
<MST_input, Conformational_ensemble_analysis_traits>                       MST_module;

// The module input and the module itself
//i===============================================================================
class Watershed_transform_input : public SBL::Modules::Module_input
{
  NNG_module* nng_builder_module_ptr;
public:

  //Second define the constructor that will initialize these data
  //structures,
  Watershed_transform_input(NNG_module& nng_builder_module)
    : nng_builder_module_ptr(&nng_builder_module)
  {}

  Conformational_ensemble_analysis_traits::Nearest_neighbors_graph& get_graph(){return this->nng_builder_module_ptr->get_nearest_neighbors_graph();}    
};

typedef SBL::Modules::T_Morse_theory_based_watershed_transform_module
<Watershed_transform_input, Conformational_ensemble_analysis_traits, true> Watershed_transform_module;

// The module input and the module itself
//i===============================================================================
class Maxima_to_reference_input : public SBL::Modules::Module_input
{
  NNG_module* nng_builder_module_ptr;
  Watershed_transform_module* clustering_module_ptr;
  std::map<unsigned, Conformational_ensemble_analysis_traits::Conformation> maxima;

public:

  //Second define the constructor that will initialize these data
  //structures,
  Maxima_to_reference_input(NNG_module& nng_builder_module, Watershed_transform_module& clustering_module)
    : nng_builder_module_ptr(&nng_builder_module),
      clustering_module_ptr(&clustering_module)
  {}

  std::map<unsigned, Conformational_ensemble_analysis_traits::Conformation>&
  get_maxima()
  {
    if(maxima.empty())
      {
	std::vector<boost::graph_traits<Conformational_ensemble_analysis_traits::Nearest_neighbors_graph>::vertex_descriptor>
	  maxima_vertices;
	clustering_module_ptr->get_watershed_transform_for_maxima().get_maxima(std::back_inserter(maxima_vertices));
	for(unsigned i = 0; i < maxima_vertices.size(); i++)
	  maxima.insert(std::make_pair(maxima_vertices[i], nng_builder_module_ptr->get_nearest_neighbors_graph()[maxima_vertices[i]]));
      }
    return maxima;
  }

};

typedef SBL::Modules::T_Conformational_ensemble_reference_samples_module
<Maxima_to_reference_input, Conformational_ensemble_analysis_traits> Maxima_to_reference_module;



#endif
